#' ---
#' title: "Foundations 2 - Probability, [independence](../../../glossary.md#independence-of-observations), and conditional probability"
#' output: html_notebook
#' ---
#'

#' # Foundations 2: Probability, independence, and conditional probability
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.4, equations (0.5)-(0.16)
#' ([0.4 Probability from scratch](../../../stats.md#04-probability-from-scratch))
#' **Assumes:** `F1`.
#'
#' **Next:** [F3 Distributions](F3_distributions.nb.html).
#'
#' ## Where we are
#'
#' F1 ended with two loose ends. The first was about the data: every [sample](../../../glossary.md#sample)
#' gave a different [mean](../../../glossary.md#mean), so any answer we compute "could have come out
#' otherwise". The mathematics of "could have come out otherwise" is
#' **[probability](../../../glossary.md#probability)**, and it sits underneath
#' every [p-value](../../../glossary.md#p-value),
#' [confidence interval](../../../glossary.md#confidence-interval) and error
#' rate in this course.
#'
#' The second loose end was about code: we typed the same few lines again and
#' again. This notebook fixes that first, by writing **functions**, and then
#' uses those functions to learn the rules of probability.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | probability as a long-run frequency | writing a function: `function()`, arguments, the returned value |
#' | the "or" and "and" rules, and the assumption the "and" rule needs | comparisons that give TRUE/FALSE; `&` and `\|` |
#' | [independence](../../../glossary.md#independent-events), the assumption biology breaks most often | a function that calls another function |
#' | [conditional probability](../../../glossary.md#conditional-probability) and [Bayes' theorem](../../../glossary.md#bayes-theorem) | default values, and returning a list or a table |
#' | [expected value](../../../glossary.md#expected-value), [variance](../../../glossary.md#variance), and why averaging works | a function that draws a figure; the course library |

#' ## 0. Setup
#'
#' The same lines as in F1: find the course folder, load the course helpers
#' and fix the seed.

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)

course$setup("F2_probability_basics")
set.seed(1)

#' ## 1. Your first function
#'
#' In F1 we drew a sample and took its mean in three different places. Each
#' time the lines were nearly the same. A **function** packs those lines up
#' under one name. You write it once; after that, one short line runs it.
#'
#' A function in R looks like this:
#'
#' ```r
#' name_of_function <- function(first_input, second_input) {
#'   ...lines that do the work...
#'   the_answer
#' }
#' ```
#'
#' - `function(...)` makes the function, and `<-` stores it under a name, like
#'   any other value.
#' - The names in brackets are the **arguments**: the inputs. Inside the
#'   function they act like ordinary [variables](../../../glossary.md#variable).
#' - The value of the **last line** is what the function hands back. You can
#'   also write `return(the_answer)` to make that explicit.
#' - The comment lines above a function say what it does, what goes in and
#'   what comes out. Write them every time; you will thank yourself later.
#'
#' Our first function draws one random sample and returns its mean. The second
#' one *calls the first* many times, which is the experiment-repeating loop of
#' F1 Section 7 written once and for all. Its last argument,
#' `n_repeats = 1000`, has a **default value**: if you do not give it, it is
#' 1000.
#'
#' The first line of the chunk is a comment that says these two functions are
#' also saved in the **course library**, in the file
#' `statsR/biostat/sampling.R`. Later notebooks load them from there instead
#' of writing them again. F4 shows how that works; for now, notice the comment
#' whenever you see it.

#+ sampling_functions
# Saved in the course library as biostat/sampling.R
# Draw n different values at random from `values` and return their mean.
#   values  the population to sample from (a numeric vector)
#   n       the sample size
mean_of_random_sample <- function(values, n) {
  one_sample <- sample(values, n)
  mean(one_sample)
}

# Repeat the experiment "sample n values and take the mean" many times.
# Returns a vector with one sample mean per repeat; its spread is the
# standard error of the mean for samples of size n.
sampling_distribution <- function(values, n, n_repeats = 1000) {
  means <- numeric(n_repeats)               # n_repeats zeros, filled in below
  for (i in 1:n_repeats) {
    means[i] <- mean_of_random_sample(values, n)
  }
  means
}

#' Defining a function prints nothing; it only stores the recipe. Now we
#' **call** it. We remake F1's [population](../../../glossary.md#population) of 100,000 mouse weights and rebuild
#' F1's sampling-distribution table. In F1 that took a loop inside a loop; now
#' each row is one function call.
#'
#' The arguments can be given by position (`sampling_distribution(population,
#' 10)`) or by name (`n_repeats = 2000`). Naming them makes a call easier to
#' read.

#+ use_sampling
population <- stats::rnorm(100000, 24, 2)
sigma <- sqrt(mean((population - mean(population))^2))

cat("one sample of 10, its mean:", round(mean_of_random_sample(population, 10), 3), "\n")

sizes <- c(3, 10, 30, 100)
sd_of_means <- numeric(length(sizes))
for (i in seq_along(sizes)) {
  means <- sampling_distribution(population, sizes[i])
  sd_of_means[i] <- stats::sd(means)
}
course$show_table(data.frame(n = sizes, sd_of_means = sd_of_means,
                             sigma_over_sqrt_n = sigma / sqrt(sizes)))

#' **What you see.** The same pattern as in F1: the spread of the sample means
#' follows $\sigma/\sqrt{n}$. The difference is in the code. The loop over
#' repeats now lives inside `sampling_distribution`, written once, and every
#' later notebook can use it.
#'
#' ## 2. A function that draws a figure
#'
#' F1 also drew many [histograms](../../../glossary.md#histogram), each followed by a vertical line for the true
#' mean and a legend. That is another repeated block, so it becomes another
#' function.
#'
#' The function takes a named vector of vertical lines, label = position, for
#' example `c("true mean" = 24)`. Each line gets the next colour from
#' `LINE_COLOURS`. `PALETTE` holds the named colours used in every figure of
#' the course: blue for data, red for the truth, grey for background.
#' Arguments it does not use itself (such as `xlim`) can be passed on to
#' `graphics::hist` through `...`, R's way of saying "anything else".

#+ plot_functions
# Saved in the course library as biostat/plots.R
PALETTE <- c(blue = "#2166ac", red = "#b2182b", orange = "#e08214",
             green = "#1b7837", purple = "#762a83", grey = "#636363",
             light = "#bdbdbd")
LINE_COLOURS <- c("#b2182b", "#2166ac", "#e08214", "#1b7837", "#762a83")

# Draw a histogram of `values` with labelled vertical lines.
#   values  the numbers to show
#   lines   a named vector c(label = x position); each gets a vertical line
#   breaks  the number of bins, or the bin edges
#   freq    FALSE rescales the bars so their total area is 1
#   add     TRUE draws on top of the existing plot
#   ...     anything else is passed to graphics::hist (xlim, ylim, ...)
hist_with_lines <- function(values, lines = NULL, breaks = 40, col = "#2166ac",
                            main = "", xlab = "", ylab = "count", freq = TRUE,
                            add = FALSE, ...) {
  graphics::hist(values, breaks = breaks, col = grDevices::adjustcolor(col, 0.75),
                 border = "white", main = main, xlab = xlab, ylab = ylab,
                 freq = freq, add = add, ...)
  if (length(lines) > 0) {
    colours <- LINE_COLOURS[(seq_along(lines) - 1) %% length(LINE_COLOURS) + 1]
    line_types <- ifelse(seq_along(lines) == 1, 1, 2)
    graphics::abline(v = lines, col = colours, lwd = 2, lty = line_types)
    graphics::legend("topright", legend = names(lines), col = colours,
                     lwd = 2, lty = line_types, bty = "n", cex = 0.8)
  }
  invisible(NULL)
}

#' Two new pieces of R appear inside it. `seq_along(lines)` counts 1, 2, ...
#' for each line, and `%%` is the remainder after division, so the colours
#' start again from the first if there are more lines than colours.
#' `ifelse(test, a, b)` picks `a` where the test is TRUE and `b` where it is
#' FALSE: here a solid line for the first mark and dashed lines after.
#' `invisible(NULL)` returns nothing, quietly; a plot function is used for
#' what it draws.
#'
#' Here it is in use: the [sampling distribution](../../../glossary.md#sampling-distribution) for $n = 10$, now in a few
#' lines.

#+ fig_sampling_distribution
means_10 <- sampling_distribution(population, 10)

course$show_plot("sampling_distribution_n10", function() {
  hist_with_lines(means_10, lines = c("true mean" = mean(population)),
                  main = "1,000 experiments with n = 10", xlab = "sample mean (g)",
                  ylab = "experiments")
}, width = 6.5, height = 3.6)

#' **What you see.** The familiar bell of sample means, centred on the truth.
#' With the two functions written, we can turn to probability itself.
#'
#' ## 3. A probability is a long-run frequency
#'
#' Why does the histogram above have that shape, and how often does an
#' experiment miss by more than 1 g? Questions like these need probability.
#'
#' "The probability of heads is 0.5" is a claim about what happens if you keep
#' flipping, not about the next flip. If you repeat a process $n$ times and the
#' [outcome](../../../glossary.md#outcome) $A$ happens $n_A$ times, then
#'
#' $$P(A) \approx \frac{n_A}{n} \quad\text{for large } n, \qquad \sum_{\text{all outcomes } o} P(o) = 1$$
#'
#' where $P(A)$ is the probability of $A$, $n_A$ the number of times it
#' happened in $n$ tries, and the second formula (eq. (0.5)) says the
#' probabilities of all possible outcomes add up to 1.
#'
#' To watch this happen we need two small functions. `simulate_events` makes
#' $n$ yes/no outcomes, each "yes" with a given probability. It works by
#' drawing [uniform](../../../glossary.md#uniform-distribution) random numbers between 0 and 1 (`stats::runif(n)`): a
#' number is below 0.3 with probability 0.3, so `stats::runif(n) < 0.3` is TRUE
#' about 30% of the time. `running_proportion` gives the proportion of "yes"
#' after each try: `cumsum` is the running total (1st, 1st + 2nd, ...), and
#' `seq_along(events)` is the count of tries so far (1, 2, ..., n).
#'
#' Arithmetic on TRUE/FALSE treats TRUE as 1 and FALSE as 0, so the mean of a
#' TRUE/FALSE vector is the proportion of TRUE, exactly like the 0/1 column in
#' F1.

#+ probability_functions
# Saved in the course library as biostat/probability.R
# Return n TRUE/FALSE outcomes, each TRUE with the given probability.
simulate_events <- function(probability, n) {
  stats::runif(n) < probability
}

# The proportion of TRUE after 1, 2, ..., n tries (one value per try).
running_proportion <- function(events) {
  cumsum(events) / seq_along(events)
}

#' Now four people each flip a fair coin 20,000 times and we follow their
#' running proportion of heads.

#+ fig_long_run
course$show_plot("long_run_frequency", function() {
  graphics::plot(NA, xlim = c(1, 20000), ylim = c(0, 1), log = "x",
                 xlab = "number of flips (log scale)", ylab = "proportion of heads so far",
                 main = "Four sequences of coin flips settle on P(heads) = 0.5")
  for (colour in c("blue", "orange", "green", "purple")) {
    flips <- simulate_events(0.5, 20000)                 # TRUE = heads
    graphics::lines(1:20000, running_proportion(flips), col = PALETTE[[colour]])
  }
  graphics::abline(h = 0.5, col = PALETTE[["red"]], lty = 2, lwd = 1.5)
})

#' `PALETTE[["red"]]` takes one element out of a named vector by its name.
#'
#' **What you see.** All four lines wander over the first 100 flips and then
#' pinch together around 0.5. That value is the probability. It says nothing
#' about the *next* flip. A probability describes a repeated process, never a
#' single outcome, which is exactly what makes confidence intervals and
#' p-values easy to misread (F5).
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.5")

#' ## 4. "Or" adds
#'
#' Once probabilities are long-run frequencies, the rules for combining them
#' follow from counting. The first rule: if two outcomes cannot happen
#' together (a die cannot show 1 and 2 at once), the chance of one *or* the
#' other is the sum (eq. (0.6)):
#'
#' $$P(A \text{ or } B) = P(A) + P(B) \qquad \text{(if } A, B \text{ cannot both happen)}$$
#'
#' where $A$ = "the die shows 1" and $B$ = "the die shows 2", each with
#' probability $1/6 \approx 0.167$.
#'
#' | R | Meaning |
#' |---|---|
#' | `sample(1:6, n, replace = TRUE)` | n rolls of a die (base R) |
#' | `die == 1` | TRUE where the roll is 1, FALSE elsewhere (note the double `==`) |
#' | `(die == 1) \| (die == 2)` | TRUE if either is TRUE ("or") |

#+ die
die <- sample(1:6, 200000, replace = TRUE)
p_one <- mean(die == 1)
p_two <- mean(die == 2)
p_one_or_two <- mean((die == 1) | (die == 2))

cat(sprintf("P(1) = %.4f   P(2) = %.4f\n", p_one, p_two))
cat(sprintf("P(1) + P(2)        = %.4f   <- the rule\n", p_one + p_two))
cat(sprintf("P(1 or 2) observed = %.4f\n", p_one_or_two))

#+ fig_die
face_proportions <- sapply(1:6, function(face) mean(die == face))

course$show_plot("die", function() {
  graphics::barplot(face_proportions, names.arg = 1:6,
                    col = c(PALETTE[["red"]], PALETTE[["red"]], rep(PALETTE[["light"]], 4)),
                    xlab = "die shows", ylab = "proportion of rolls",
                    main = "P(1 or 2) = red + red = 1/6 + 1/6")
  graphics::abline(h = 1 / 6, lty = 3)
}, width = 6, height = 3.4)

#' **What you see.** Both numbers are about $2/6 = 0.333$; in the picture
#' "1 or 2" is the two red bars together. The line
#' `sapply(1:6, function(face) mean(die == face))` is a one-line loop: it runs
#' a small unnamed function once for each face and collects the six answers.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.6")

#' ## 5. "And" multiplies, but only for independent events
#'
#' The second rule is the one that matters most in biology, because it comes
#' with a condition. Two [events](../../../glossary.md#event) are
#' **independent** when knowing one happened tells you nothing about the
#' other. Then the chance of both is the product (eq. (0.7)):
#'
#' $$P(A \text{ and } B) = P(A) \times P(B) \qquad \text{(if } A, B \text{ are independent)}$$
#'
#' where $A$ = "coin 1 lands heads" and $B$ = "coin 2 lands heads".
#'
#' To see the condition fail, we compare two separate coins with two coins
#' *welded together*, so they always land the same way. Each coin on its own
#' is fair in both cases. `&` means "and": TRUE only where both are TRUE.
#'
#' Writing the comparison as a function means we can check any pair of coins
#' with one call. It returns a one-row table, and `rbind` stacks two of them.

#+ coins
# Compare the product rule with the observed chance of both being TRUE.
and_rule_check <- function(name, first, second) {
  data.frame(pair = name,
             p_first = mean(first),
             p_second = mean(second),
             product_rule = mean(first) * mean(second),
             p_both_observed = mean(first & second))
}

coin_1 <- simulate_events(0.5, 200000)
coin_2 <- simulate_events(0.5, 200000)     # flipped separately
coin_3 <- coin_1                            # welded to coin 1: always the same

coins <- rbind(and_rule_check("two separate coins", coin_1, coin_2),
               and_rule_check("two welded coins", coin_1, coin_3))
course$show_table(coins)

#+ fig_independence
course$show_plot("independence", function() {
  graphics::par(mfrow = c(1, 2))
  observed_colours <- c(PALETTE[["blue"]], PALETTE[["red"]])
  for (i in 1:2) {
    graphics::barplot(c(coins$product_rule[i], coins$p_both_observed[i]),
                      names.arg = c("product rule", "observed"), ylim = c(0, 0.6),
                      col = c(PALETTE[["light"]], observed_colours[i]),
                      main = coins$pair[i], ylab = "P(both heads)")
  }
}, width = 9, height = 3.4)

#' **What you see.** For separate coins the product (0.25) matches what
#' happened. For welded coins each coin is still fair, yet two heads happen
#' half the time, not a quarter: the rule is wrong by a factor of 2. The rule
#' was never about the single coins; it was about their **independence**.
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.7", "0.25")

#' ## 6. Independence at the scale of an experiment
#'
#' Welded coins look silly, but they are the F1 SuperPlot in disguise. Cells
#' from one mouse are partly "welded" to each other through the mouse they
#' share. What does that do to the mean of an experiment?
#'
#' Compare two designs that each produce 120 numbers: **(a)** 120 independent
#' measurements; **(b)** 6 mice x 20 cells, where the cells of one mouse share
#' that mouse's level. For (b), `stats.md` eq. (0.33) gives the variance of
#' the mean:
#'
#' $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n m}\big[1 + (m - 1)\rho\big]$$
#'
#' where $n = 6$ mice, $m = 20$ cells per mouse, $\sigma^2$ the total variance
#' of one measurement, and $\rho$ the
#' [intraclass correlation](../../../glossary.md#intraclass-correlation): the
#' share of the variance that lies between mice. The naive formula
#' $s/\sqrt{nm}$ leaves out the bracket. That is the product rule used where
#' independence fails.
#'
#' The function below makes one clustered dataset. It will come back in F4,
#' in Topic 1 and in Topic 14, so it goes into the library, in a file for
#' functions that make up data: `biostat/simulate.R`. It returns a **list**
#' of two vectors, the values and the unit each belongs to; you take one out
#' with `$`, as in `result$values`.

#+ simulate_functions
# Saved in the course library as biostat/simulate.R
# Simulate `per_unit` measurements on each of `n_units` units (e.g. cells in
# mice). Each unit gets its own level, mean + Normal(0, sd_between); each
# measurement adds its own noise, Normal(0, sd_within). Returns a list with
# `values` and `unit` (which unit each value belongs to).
clustered_sample <- function(n_units, per_unit, sd_between, sd_within, mean = 0) {
  unit_level <- stats::rnorm(n_units, mean, sd_between)
  unit <- rep(1:n_units, each = per_unit)
  values <- unit_level[unit] + stats::rnorm(n_units * per_unit, 0, sd_within)
  list(values = values, unit = unit)
}

#' Now we run each design 4,000 times. In each run we keep the mean, and for
#' design (b) also the naive SE, $s/\sqrt{120}$. The total variance of one
#' measurement is 2 in both designs: for (b) it is 1 between mice plus 1
#' within, so $\rho = 0.5$.

#+ clustered
N_MICE <- 6
CELLS <- 20
REPEATS <- 4000

means_independent <- numeric(REPEATS)
means_clustered <- numeric(REPEATS)
naive_se_clustered <- numeric(REPEATS)
for (r in 1:REPEATS) {
  independent <- stats::rnorm(N_MICE * CELLS, 0, sqrt(2))
  clustered <- clustered_sample(N_MICE, CELLS, sd_between = 1, sd_within = 1)$values
  means_independent[r] <- mean(independent)
  means_clustered[r] <- mean(clustered)
  naive_se_clustered[r] <- stats::sd(clustered) / sqrt(N_MICE * CELLS)
}

rho <- 1 / (1 + 1)
formula_sd <- sqrt(2 / (N_MICE * CELLS) * (1 + (CELLS - 1) * rho))
course$show_table(data.frame(
  quantity = c("(a) 120 independent: true SD of the mean",
               "(b) 6 mice x 20 cells: true SD of the mean",
               "(b) what s / sqrt(120) claims",
               "(b) eq. (0.33)"),
  value = c(stats::sd(means_independent), stats::sd(means_clustered),
            mean(naive_se_clustered), formula_sd)), digits = 4)

#' **What you see.** Both designs have 120 rows, but the mean of (b) varies
#' about 3 times as much, exactly as eq. (0.33) predicts. The naive formula
#' reports the precision of (a) for data from (b). Our histogram function shows
#' the two sampling [distributions](../../../glossary.md#distribution); the arrow is the 95% range the naive
#' formula claims for (b).

#+ fig_pseudoreplication
course$show_plot("pseudoreplication", function() {
  bins <- seq(-1.8, 1.8, length.out = 60)
  hist_with_lines(means_independent, breaks = bins, col = PALETTE[["blue"]],
                  ylim = c(0, 820), main = "Same number of rows, very different uncertainty",
                  xlab = "mean of one experiment", ylab = "experiments (of 4000)")
  hist_with_lines(means_clustered, breaks = bins, col = PALETTE[["red"]], add = TRUE)
  naive <- mean(naive_se_clustered)
  graphics::arrows(-1.96 * naive, 740, 1.96 * naive, 740, code = 3, length = 0.06)
  graphics::text(0, 790, "what the naive 95% range claims for (b)", cex = 0.8)
  graphics::legend("topleft", bty = "n", cex = 0.8,
                   fill = c(PALETTE[["blue"]], PALETTE[["red"]]),
                   legend = c("(a) 120 independent", "(b) 6 mice x 20 cells"))
})

#' **What you see.** The blue histogram (independent data) is narrow; the red
#' one (clustered data) is about three times wider. The arrow fits blue, not
#' red. This is [pseudoreplication](../../../glossary.md#pseudoreplication) in
#' numbers. In exercise E1 it turns $p = 0.06$ into $p = 2 \times 10^{-12}$.
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.33")

#' ## 7. Conditional probability: $P(A \mid B)$ is not $P(B \mid A)$
#'
#' So far every probability was about the whole population of outcomes. Often
#' we know something already and want the probability *given* that. A patient
#' has tested positive: how likely is it that they have the disease?
#'
#' $P(A \mid B)$, "the probability of $A$ given $B$", is the probability of
#' $A$ among only the cases where $B$ happened (eq. (0.8)). Turning it around
#' needs **Bayes' theorem** (eq. (0.9)):
#'
#' $$P(A \mid B) = \frac{P(A \text{ and } B)}{P(B)}, \qquad
#' P(A \mid B) = \frac{P(B \mid A)\,P(A)}{P(B)}$$
#'
#' where $P(A \text{ and } B)$ is the chance both happen and $P(B)$ the
#' overall chance of $B$. In a screening test, $A$ = "has the disease" and
#' $B$ = "tests positive". Then $P(B \mid A)$ is the **sensitivity**, $P(A)$
#' the **prevalence**, and $P(A \mid B)$, the positive predictive value, is
#' what the patient wants to know.
#'
#' We write two functions. `screening_test` simulates people and test results
#' and returns them as a table. `positive_predictive_value` computes
#' $P(A \mid B)$ straight from Bayes' theorem, with
#' $P(B) = \text{sens} \times \text{prev} + (1 - \text{spec}) \times (1 - \text{prev})$:
#' the positives come from the ill who are caught plus the healthy who are
#' wrongly flagged. Having both lets us check the formula against the
#' simulation.
#'
#' `ifelse(condition, x, y)` takes `x` where the condition is TRUE and `y`
#' where it is FALSE: the ill test positive with probability `sensitivity`,
#' the healthy with probability `1 - specificity`.

#+ screening_functions
# Saved in the course library as biostat/probability.R
# Simulate a disease screen. Returns a table with one row per person and two
# TRUE/FALSE columns: `diseased` and `positive`.
screening_test <- function(n_people, prevalence, sensitivity, specificity) {
  diseased <- simulate_events(prevalence, n_people)
  positive_if_ill <- simulate_events(sensitivity, n_people)
  positive_if_healthy <- simulate_events(1 - specificity, n_people)
  positive <- ifelse(diseased, positive_if_ill, positive_if_healthy)
  data.frame(diseased = diseased, positive = positive)
}

# P(diseased | positive) from Bayes' theorem (stats.md eq. (0.9)).
positive_predictive_value <- function(prevalence, sensitivity, specificity) {
  p_positive <- sensitivity * prevalence + (1 - specificity) * (1 - prevalence)
  sensitivity * prevalence / p_positive
}

#' Now one million people, 1% of them ill, and a test that is 99% sensitive
#' and 95% specific (5% of healthy people test positive).
#'
#' | R | Meaning |
#' |---|---|
#' | `people[people$diseased, ]` | only the rows where `diseased` is TRUE (all columns) |
#' | `table(a, b)` | count every combination of two columns |

#+ screening
people <- screening_test(1000000, prevalence = 0.01, sensitivity = 0.99,
                         specificity = 0.95)
print(table(diseased = people$diseased, positive = people$positive))

ill <- people[people$diseased, ]
tested_positive <- people[people$positive, ]
cat(sprintf("\nP(positive | diseased) = %.3f   (the sensitivity)\n", mean(ill$positive)))
cat(sprintf("P(diseased | positive) = %.3f   (simulated)\n", mean(tested_positive$diseased)))
cat(sprintf("P(diseased | positive) = %.3f   (Bayes' theorem)\n",
            positive_predictive_value(0.01, 0.99, 0.95)))

#' **What you see.** The test catches 99% of ill people, yet only about 17% of
#' positives are ill, and Bayes' theorem gives the same 0.167 as the
#' simulation. Healthy people outnumber ill ones 99 to 1, so a 5%
#' false-positive *rate* produces far more false positives than true ones.
#' Counting them makes it plain.

#+ fig_screening
true_positives <- sum(people$positive & people$diseased)
false_positives <- sum(people$positive & !people$diseased)

course$show_plot("screening", function() {
  share <- true_positives / (true_positives + false_positives)
  centres <- graphics::barplot(c(true_positives, false_positives),
                               names.arg = c("true positives (ill)", "false positives (healthy)"),
                               col = c(PALETTE[["green"]], PALETTE[["red"]]),
                               ylim = c(0, false_positives * 1.2),
                               ylab = "people with a positive test",
                               main = sprintf("P(diseased | positive) = %s / %s = %.2f",
                                              format(true_positives, big.mark = ","),
                                              format(true_positives + false_positives, big.mark = ","),
                                              share))
  graphics::text(centres, c(true_positives, false_positives) + 2500,
                 format(c(true_positives, false_positives), big.mark = ","))
}, width = 6.5, height = 3.6)

#' `!` means "not": `!people$diseased` is TRUE for the healthy.
#'
#' This asymmetry is also the classic p-value mistake (F5). A p-value is
#' $P(\text{data this extreme} \mid \text{no effect})$, but people read it as
#' $P(\text{no effect} \mid \text{data this extreme})$. Those two can be as
#' different as 0.99 and 0.17.
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.8", "0.9")

#' ## 8. Expected value and variance
#'
#' The rules so far were about single events. A measurement like a weight is
#' a number that varies, and for those we need two summaries: where it is
#' centred and how far it spreads. Formally, for a random quantity $X$ (eqs.
#' (0.10)-(0.13)):
#'
#' $$E[X] = \mu, \qquad \operatorname{Var}(X) = E\big[(X - \mu)^2\big] = \sigma^2, \qquad \sigma = \sqrt{\operatorname{Var}(X)}$$
#'
#' where $E[\cdot]$ is the expected value (the long-run average), $\mu$ the
#' mean, $\operatorname{Var}(X)$ the variance (the long-run average *squared*
#' distance from $\mu$) and $\sigma$ the
#' [standard deviation](../../../glossary.md#standard-deviation), in the
#' original units.
#'
#' Why square the distances? Try the alternatives on 500,000 values with
#' $\mu = 10$ and $\sigma = 3$.

#+ expectation
MU <- 10
SIGMA <- 3
x <- stats::rnorm(500000, MU, SIGMA)

course$show_table(data.frame(
  average_of = c("(X - mu)", "|X - mu|", "(X - mu)^2  = variance", "sqrt of the variance = SD"),
  value = c(mean(x - MU), mean(abs(x - MU)), mean((x - MU)^2), sqrt(mean((x - MU)^2)))),
  digits = 4)

#' **What you see.** The plain average distance is 0, because positive and
#' negative distances cancel. The average absolute distance works but is hard
#' to do algebra with. The average squared distance is the variance, 9, and
#' its square root, 3, is the SD.
#'
#' A rule of thumb follows for bell-shaped data: about 68% of values lie
#' within 1 SD of the mean and about 95% within 2 SD. The function below
#' measures that fraction for any data, so Problem 3 can test whether the rule
#' survives skewed data.

#+ fig_sd_bands
# The fraction of values within k standard deviations of their mean.
fraction_within <- function(values, k) {
  distance <- abs(values - mean(values))
  mean(distance < k * stats::sd(values))
}

within_1 <- fraction_within(x, 1)
within_2 <- fraction_within(x, 2)

course$show_plot("sd_bands", function() {
  bins <- seq(-6, 26, length.out = 100)
  graphics::hist(x, breaks = bins, col = PALETTE[["light"]], border = "white",
                 xlim = c(-2, 22), main = "mu = 10, sigma = 3", xlab = "x", ylab = "count")
  graphics::hist(x[abs(x - MU) < 2 * SIGMA], breaks = bins, add = TRUE, border = "white",
                 col = grDevices::adjustcolor(PALETTE[["orange"]], 0.6))
  graphics::hist(x[abs(x - MU) < SIGMA], breaks = bins, add = TRUE, border = "white",
                 col = grDevices::adjustcolor(PALETTE[["red"]], 0.6))
  graphics::legend("topright", bty = "n", cex = 0.85,
                   fill = c(PALETTE[["orange"]], PALETTE[["red"]]),
                   legend = c(sprintf("within 2 SD: %.1f%%", 100 * within_2),
                              sprintf("within 1 SD: %.1f%%", 100 * within_1)))
})

#+ watch_6
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.10", "0.13")

#' ## 9. Variances add for independent things, so averaging works
#'
#' We can now explain the $\sigma/\sqrt{n}$ that keeps appearing. It comes
#' from one more rule. The variance of a sum has a
#' [covariance](../../../glossary.md#covariance) term (eq. (0.15)):
#'
#' $$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y) + 2\operatorname{Cov}(X, Y)$$
#'
#' where $\operatorname{Cov}(X, Y)$ (eq. (0.16)) is 0 when $X$ and $Y$ are
#' independent. Averaging $n$ independent values then divides the variance by
#' $n$ (eqs. (0.27)-(0.28)):
#'
#' $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar Y) = \frac{\sigma}{\sqrt n}$$
#'
#' where $\bar Y$ is the average of $n$ values each with SD $\sigma$, and SE
#' the [standard error](../../../glossary.md#standard-error).
#'
#' First the sum rule, for an independent pair and for a pair where the
#' second is a copy of the first.

#+ sum_rule
X <- stats::rnorm(200000)
Y <- stats::rnorm(200000)
Z <- X

course$show_table(data.frame(
  pair = c("X, Y independent", "X, Z identical"),
  sum_of_variances = c(stats::var(X) + stats::var(Y), stats::var(X) + stats::var(Z)),
  variance_of_sum = c(stats::var(X + Y), stats::var(X + Z))))

#' **What you see.** Independent: the variances add, 1 + 1 = 2. Identical: the
#' sum has variance 4. The extra 2 is the covariance term.
#'
#' Now the averaging rule. `sd_of_average` repeats "average k independent
#' values" many times and returns the SD of those averages.
#' `matrix(values, ncol = k)` arranges the draws in a table of numbers with
#' `k` columns, one repeat per row, and `rowMeans` averages each row.

#+ fig_se_vs_n
# SD of the average of k independent Normal(0, 1) values, by simulation.
sd_of_average <- function(k, n_repeats = 20000) {
  draws <- matrix(stats::rnorm(n_repeats * k), ncol = k)
  averages <- rowMeans(draws)
  stats::sd(averages)
}

ks <- c(1, 4, 16, 64, 256)
simulated <- sapply(ks, sd_of_average)

course$show_plot("se_vs_n", function() {
  graphics::plot(ks, simulated, log = "xy", pch = 19, cex = 1.4, col = PALETTE[["red"]],
                 xlab = "k values averaged", ylab = "SD of the average",
                 main = "Quadruple the sample, halve the standard error")
  k_grid <- exp(seq(0, log(256), length.out = 50))
  graphics::lines(k_grid, 1 / sqrt(k_grid), col = PALETTE[["blue"]], lwd = 2)
  graphics::legend("topright", bty = "n", pch = c(19, NA), lwd = c(NA, 2),
                   col = c(PALETTE[["red"]], PALETTE[["blue"]]),
                   legend = c("simulated SD of the average", "sigma / sqrt(k)"))
}, width = 6.5, height = 3.8)

#' **What you see.** The red points sit on the blue curve $1/\sqrt{k}$; on
#' log-log axes it is a straight line. To halve your uncertainty you must
#' **quadruple** your sample, and the rule needs **independence**: 20 cells
#' from each of 6 mice do not divide the variance by 120 (Section 6).
#'
#' F3 takes the next step: instead of simulating a quantity and looking at its
#' histogram, it writes the whole shape down as a formula, a distribution.
#'
#' # Problems
#'
#' Replace every `.___` and run the chunk; the solution is commented out below
#' each problem. Each problem reuses a function from above, so most of the
#' work is one well-chosen call.
#'

#+ watch_7
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.15", "0.16", "0.27", "0.28")

#' ## Problem 1: The same test in a different population
#'
#' The screening figure showed that most positives are false at 1%
#' prevalence. Tests are often moved from the general population to a
#' high-risk clinic.
#'
#' **Your task.** For each prevalence, simulate 400,000 people with the same
#' test (99% sensitive, 95% specific) using `screening_test`, and compute
#' $P(\text{diseased} \mid \text{positive})$ from the simulation and from
#' `positive_predictive_value`.
#'
#' **Hint.** $P(\text{diseased} \mid \text{positive})$ is the mean of the
#' `diseased` column among the rows where `positive` is TRUE.
#'
#' **What you should see.** The two right-hand columns agree, and they climb
#' from near 0 to near 1 as the prevalence grows.

#+ problem1
exercise({
  prevalences <- c(0.001, 0.01, 0.1, 0.3, 0.6)
  simulated_ppv <- numeric(5)
  bayes_ppv <- numeric(5)
  for (i in 1:5) {
    people <- screening_test(400000, .___, 0.99, 0.95)
    simulated_ppv[i] <- mean(people$diseased[people$positive])
    bayes_ppv[i] <- .___
  }
  course$show_table(data.frame(prevalence = prevalences, simulated = simulated_ppv,
                               bayes = bayes_ppv))
  course$show_plot("problem1_prevalence", function() {
    graphics::plot(prevalences, bayes_ppv, type = "b", log = "x", pch = 19,
                   col = PALETTE[["red"]], xlab = "prevalence",
                   ylab = "P(diseased | positive)", main = "Same test, different populations")
  }, width = 6, height = 3.6)
})
## SOLUTION (uncomment to check)
# prevalences <- c(0.001, 0.01, 0.1, 0.3, 0.6)
# simulated_ppv <- numeric(5)
# bayes_ppv <- numeric(5)
# for (i in 1:5) {
#   people <- screening_test(400000, prevalences[i], 0.99, 0.95)
#   simulated_ppv[i] <- mean(people$diseased[people$positive])
#   bayes_ppv[i] <- positive_predictive_value(prevalences[i], 0.99, 0.95)
# }
# course$show_table(data.frame(prevalence = prevalences, simulated = simulated_ppv,
#                              bayes = bayes_ppv))
# course$show_plot("problem1_prevalence", function() {
#   graphics::plot(prevalences, bayes_ppv, type = "b", log = "x", pch = 19,
#                  col = PALETTE[["red"]], xlab = "prevalence",
#                  ylab = "P(diseased | positive)", main = "Same test, different populations")
# }, width = 6, height = 3.6)

#' **Explanation.** The test has not changed. What changes is how likely the
#' disease was *before* testing: at 0.1% prevalence a positive is almost
#' always false, at 60% almost always real. That is Bayes' theorem, and it is
#' why $p = 0.04$ means something different for one planned hypothesis than
#' for the 500th gene you looked at (Topic 8).
#'
#' ## Problem 2: How much does dependence cost?
#'
#' Section 6 used one strength of mouse effect. Now vary it.
#'
#' **Your task.** For each mouse SD, simulate 2,000 experiments of 6 mice x 20
#' cells with `clustered_sample`, and compare the true SD of the mean with the
#' naive $s/\sqrt{120}$.
#'
#' **Hints.** The between-mouse SD is the third argument of
#' `clustered_sample`. The naive SE of one experiment is
#' `stats::sd(values) / sqrt(120)`.
#'
#' **What you should see.** A ratio of 1 with no mouse effect; about 4 with
#' mouse SD 1.5, matching $\sqrt{1 + (m - 1)\rho}$ with $m = 20$.

#+ problem2
exercise({
  mouse_sds <- c(0, 0.3, 0.7, 1.5)
  result <- data.frame()
  for (sd_mouse in mouse_sds) {
    means <- numeric(2000)
    naive <- numeric(2000)
    for (r in 1:2000) {
      values <- clustered_sample(6, 20, .___, 1)$values
      means[r] <- mean(values)
      naive[r] <- .___
    }
    rho <- sd_mouse^2 / (sd_mouse^2 + 1)
    result <- rbind(result, data.frame(
      mouse_sd = sd_mouse, icc_rho = rho, true_sd_of_mean = stats::sd(means),
      naive_se = mean(naive), too_small_by = stats::sd(means) / mean(naive),
      sqrt_1_plus_19_rho = sqrt(1 + 19 * rho)))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# mouse_sds <- c(0, 0.3, 0.7, 1.5)
# result <- data.frame()
# for (sd_mouse in mouse_sds) {
#   means <- numeric(2000)
#   naive <- numeric(2000)
#   for (r in 1:2000) {
#     values <- clustered_sample(6, 20, sd_mouse, 1)$values
#     means[r] <- mean(values)
#     naive[r] <- stats::sd(values) / sqrt(120)
#   }
#   rho <- sd_mouse^2 / (sd_mouse^2 + 1)
#   result <- rbind(result, data.frame(
#     mouse_sd = sd_mouse, icc_rho = rho, true_sd_of_mean = stats::sd(means),
#     naive_se = mean(naive), too_small_by = stats::sd(means) / mean(naive),
#     sqrt_1_plus_19_rho = sqrt(1 + 19 * rho)))
# }
# course$show_table(result)

#' **Explanation.** With $\rho = 0$ the cells really are independent and the
#' naive formula is right. As $\rho$ grows, the "too small by" column follows
#' $\sqrt{1 + (m - 1)\rho}$, the square root of the
#' [design effect](../../../glossary.md#design-effect) (Topic 1, eq. (1.8)).
#' Even $\rho = 0.08$ costs a factor of 1.5. The fix is to analyse at the
#' level of the [unit](../../../glossary.md#unit) (F1, Problem 3) or to [model](../../../glossary.md#model)
#' the grouping with a [mixed model](../../../glossary.md#mixed-model) (Topic
#' 14).
#'
#' ## Problem 3: Does the 68-95 rule survive skew?
#'
#' Gene expression and concentrations are usually right-skewed: most values
#' are modest and a few are huge. Here is such a variable, drawn with our
#' histogram function.

#+ fig_skewed
skewed <- stats::rlnorm(200000, log(100), 0.9)

course$show_plot("skewed", function() {
  hist_with_lines(skewed[skewed < 800], breaks = 80, col = PALETTE[["purple"]],
                  lines = stats::setNames(c(mean(skewed), stats::median(skewed)),
                                          c(sprintf("mean %.0f", mean(skewed)),
                                            sprintf("median %.0f", stats::median(skewed)))),
                  main = "A right-skewed variable (log-normal)", xlab = "expression")
})

#' `stats::setNames(values, names)` attaches names to a vector, which is how
#' we label the two lines.
#'
#' This is a [log-normal](../../../glossary.md#log-normal-distribution)
#' variable, a shape typical of expression data; the mean sits well to the
#' right of the [median](../../../glossary.md#median).
#'
#' **Your task.** For the [skewed](../../../glossary.md#skewness) variable and
#' for its logarithm, use `fraction_within` to get the fraction within 1 SD
#' and 2 SD of the mean, and compute the fraction below the mean.
#'
#' **Hint.** "Below the mean" is `values < mean(values)`; the mean of that is
#' the fraction.
#'
#' **What you should see.** Raw: more than 68% within 1 SD and about two
#' thirds below the mean. Logged: 68%, 95% and 50%.

#+ problem3
exercise({
  result <- data.frame()
  for (name in c("skewed", "log(skewed)")) {
    values <- if (name == "skewed") skewed else log(skewed)
    result <- rbind(result, data.frame(
      variable = name,
      within_1_sd = fraction_within(values, .___),
      within_2_sd = fraction_within(values, 2),
      below_the_mean = mean(.___)))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# result <- data.frame()
# for (name in c("skewed", "log(skewed)")) {
#   values <- if (name == "skewed") skewed else log(skewed)
#   result <- rbind(result, data.frame(
#     variable = name,
#     within_1_sd = fraction_within(values, 1),
#     within_2_sd = fraction_within(values, 2),
#     below_the_mean = mean(values < mean(values))))
# }
# course$show_table(result)

#' **Explanation.** On the raw scale about two thirds of values sit *below*
#' the mean: a few huge values drag the mean above the typical value. Taking
#' logs turns multiplicative, skewed variation into additive, symmetric
#' variation, and the rule works again. This is why expression and
#' concentrations are analysed on a
#' [log scale](../../../glossary.md#log-transform) (Topic 2).
#'
#' ## What to take away
#'
#' 1. A probability is a **long-run frequency** of a repeated process.
#' 2. "Or" adds; "and" multiplies **only under independence**.
#' 3. **Independence is the assumption biology breaks**: clustered
#'    measurements make the naive SE too small by $\sqrt{1 + (m - 1)\rho}$.
#' 4. $P(A \mid B) \neq P(B \mid A)$: a 99%-sensitive test can give mostly
#'    false positives, and a p-value is not the probability of no effect.
#' 5. Variance is the average **squared** distance from the mean; SD is its
#'    square root.
#' 6. Variances **add for independent things**, so $\mathrm{SE} = \sigma/\sqrt n$.
#' 7. In R: a function is made with `function()`, stored under a name, and
#'    hands back its last value. Write one whenever you are about to repeat
#'    yourself. The ones worth keeping go into the course library.
#'
#' **Next:** [F3 Distributions](F3_distributions.nb.html) writes whole shapes
#' of variation as formulas, and introduces **classes**: a way to keep a
#' formula and the functions that use it together.
