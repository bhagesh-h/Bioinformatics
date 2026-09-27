#' ---
#' title: "Foundations 1 - Variables, populations, and samples"
#' output: html_notebook
#' ---
#'

#' # Foundations 1: Variables, populations, and samples
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.2-§0.3
#' ([0.2 Variables](../../../stats.md#02-variables-the-things-you-measure),
#' [0.3 Populations and samples](../../../stats.md#03-populations-and-samples))
#' **Assumes:** nothing. This is the first module; it also teaches the first
#' pieces of R.
#'
#' **Next:** [F2 Probability basics](F2_probability_basics.nb.html).
#'
#' ## The one idea
#'
#' You measure a few things and want to say something about all the things. The
#' gap between the handful you measured (the **sample**) and everything you care
#' about (the **population**) is what statistics is for.
#'
#' In real research you never see the population. Here we cheat: we *invent* one,
#' so we know the true answer, then take samples from it and watch how close they
#' get. Every later module is a more sophisticated version of this.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a [variable](../../../glossary.md#variable), a [unit](../../../glossary.md#unit), and what $n$ counts | making a table (`data.frame`) |
#' | the [types of variable](../../../glossary.md#continuous-variable) and what arithmetic each allows | random numbers (`rnorm`) |
#' | [population](../../../glossary.md#population) vs [sample](../../../glossary.md#sample); [parameter](../../../glossary.md#parameter) vs [statistic](../../../glossary.md#statistic) | loops and repeating an experiment |
#' | [bias](../../../glossary.md#bias) vs precision; why the sample *size*, not the *fraction*, matters | drawing a histogram |
#'
#' ## How to use this notebook
#'
#' Run the cells from top to bottom (the Run button or Ctrl+Shift+Enter in RStudio).
#' Each code cell is preceded by a note saying **what it does**, **what goes in**
#' and **what comes out**, and followed by a note on **what you see**. Figures
#' appear under the cell that draws them and are also saved to
#' `results/r/F1_variables_populations_samples/`.
#'
#' The **problems** at the end are fill-in-the-blank: replace each
#' `.___` with the right code and run the cell. A full solution is under
#' each problem, commented out.

#' **Where this fits.** This is the first step of the story. Before any formula
#' we fix what is measured (a variable), on whom (the sample) and what we want
#' to learn about (the population). Every later module asks how a number
#' computed from a sample tells us about a population; F2 adds the language of
#' uncertainty, [probability](../../../glossary.md#probability).
#'
#' ## 0. Setup
#'
#' **What this cell does.** It finds the top folder of the course (the one that
#' contains `stats.md`), loads the helper file `statsR/course.R`,
#' creates the output folder, and fixes the random seed.
#'
#' **Inputs:** none. **Output:** the path of the results folder.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `x = 5` | `x <- 5` | store the value 5 under the name `x` (an *assignment*) |
#' | `# text` | `# text` | a comment: ignored by the computer, written for you |
#' | `import numpy as np` | `library(...)` | load a package of extra functions |
#' | `rng = np.random.default_rng(1)` | `set.seed(1)` | fix the starting point of the random number generator |
#'
#' A **seed** makes "random" numbers repeatable: run the notebook twice and you
#' get the same numbers. Change the seed and every number changes, but every
#' *conclusion* in this notebook stays the same. That is the point.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("F1_variables_populations_samples")
set.seed(1)                          # the seed: 1
cat("results folder:", OUT, "\n")

#' ## 1. A variable is something that varies
#'
#' A dataset is a table: **one row per unit** (here, a mouse) and **one column per
#' [variable](../../../glossary.md#variable)** (something you measured or recorded).
#' Almost every dataset in biology is laid out this way.
#'
#' **What this cell does.** It invents measurements for 8 mice and puts them in a
#' table.
#'
#' **Inputs:** the number of mice, `n_mice = 8`. **Output:** a table with 8 rows
#' and 6 columns.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `rng.normal(24, 2, 8)` | `rnorm(8, 24, 2)` | 8 random numbers from a bell curve with mean 24 and SD 2 (note the different order of the arguments) |
#' | `rng.integers(0, 2, 8)` | `rbinom(8, 1, 0.5)` | 8 random 0s and 1s |
#' | `rng.choice(["I","II","III"], 8)` | `sample(c("I","II","III"), 8, replace = TRUE)` | pick 8 labels at random |
#' | `["control"] * 4` | `rep("control", 4)` | repeat a value 4 times |
#' | `np.round(x, 1)` | `round(x, 1)` | round to 1 decimal place |
#' | `pd.DataFrame({"a": ..., "b": ...})` | `data.frame(a = ..., b = ...)` | a table whose columns are named `a` and `b` |

#+ variables
n_mice <- 8
mice <- data.frame(
  mouse     = paste0("m", 1:n_mice),                     # m1, m2, ..., m8
  treatment = rep(c("control", "drug"), each = 4),
  weight_g  = round(rnorm(n_mice, 24, 2), 1),
  marker    = round(rnorm(n_mice, 12, 1.5), 1),
  responded = rbinom(n_mice, 1, 0.5),                    # 0 = no, 1 = yes
  grade     = sample(c("I", "II", "III"), n_mice, replace = TRUE)
)
show_table(mice)

#' **What you see.** Eight rows, one per mouse. The **unit** is the mouse, so the
#' sample size is $n = 8$.
#'
#' Deciding what the unit is turns out to be the hardest and most important
#' question in experimental biology. Had we imaged 20 cells per mouse, the table
#' would have 160 rows but still only 8 units, because cells from one mouse are
#' not independent of each other. Counting 160 rows as 160 independent
#' observations is called [pseudoreplication](../../../glossary.md#pseudoreplication);
#' it is the most common fatal error in published biology (Topic 1, exercise E1,
#' and problem 3 below).
#'
#' ## 2. The type of a variable decides what arithmetic is allowed
#'
#' Each column above is a different **type** of variable, and the type decides
#' which summaries and methods make sense:
#'
#' | Column | Type | Average it? | Why |
#' |---|---|---|---|
#' | `weight_g`, `marker` | [continuous](../../../glossary.md#continuous-variable) | yes | any value in a range; differences mean something |
#' | `responded` | [binary](../../../glossary.md#binary-variable) | yes (!) | coded 0/1, so the average is the proportion of 1s |
#' | `grade` | [ordinal](../../../glossary.md#ordinal-variable) | careful | ordered, but is III minus II the same step as II minus I? |
#' | `treatment` | [categorical](../../../glossary.md#categorical-variable) | no | labels, not quantities |
#'
#' The binary row deserves a formula. The **[mean](../../../glossary.md#mean)** of $n$
#' values $y_1, \dots, y_n$ is
#'
#' $$\bar y = \frac{1}{n}\sum_{i=1}^{n} y_i$$
#'
#' where $\bar y$ ("y-bar") is the mean, $y_i$ the value of unit $i$, and
#' $\sum_{i=1}^{n}$ means "add up over $i = 1$ to $n$". If every $y_i$ is 0 or 1,
#' the sum counts the 1s, so $\bar y$ is the **proportion** of 1s (eqs. (0.1)
#' and (0.2) in `stats.md`).
#'
#' **What this cell does.** It computes the mean of `responded` two ways (as a
#' mean, and as count / n) and counts the categories of `grade`.
#'
#' **Inputs:** the `mice` table. **Output:** two equal numbers, and a count per grade.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `mice["responded"]` | `mice$responded` | one column of the table |
#' | `x.mean()` or `np.mean(x)` | `mean(x)` | the average |
#' | `x.sum()` | `sum(x)` | the total |
#' | `x.value_counts()` | `table(x)` | how many times each value occurs |
#' | `print(f"text {x:.3f}")` | `cat(sprintf("text %.3f\n", x))` | print text with a number rounded to 3 decimals |

#+ types
responded <- mice$responded
cat(sprintf("mean of responded        = %.3f\n", mean(responded)))
cat(sprintf("number of 1s / n_mice    = %d / %d = %.3f\n", sum(responded), n_mice,
            sum(responded) / n_mice))
cat("\ncounts of each grade:\n")
print(table(mice$grade))

#' **What you see.** The two numbers are identical: the mean of a 0/1 variable
#' *is* a proportion. That small trick lets yes/no [outcomes](../../../glossary.md#outcome) use the same
#' machinery as measurements ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13).
#'
#' The categorical case is where software can mislead you: if `treatment` had been
#' coded 1 and 2 instead of "control" and "drug", every function would happily
#' return an "average treatment" of 1.5 and never warn you.
#'
#' Here are the types side by side. Each is drawn in the way that suits it: a
#' histogram for continuous values, bars for counts of categories.
#'
#' **What this cell does.** It draws four small panels, one per column type.
#' **Inputs:** the `mice` table. **Output:** one figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `fig, ax = plt.subplots(1, 4)` | `par(mfrow = c(1, 4))` | a figure with 1 row of 4 panels |
#' | `ax[0].hist(x)` | `hist(x)` | a histogram: how many values fall in each interval |
#' | `ax[1].bar(labels, heights)` | `barplot(heights)` | bars of given heights |
#' | `show(fig, "name")` | `show_plot("name", function() {...})` | the course helper: display the figure and save it |

show_plot("variable_types", function() {
  par(mfrow = c(1, 4))
  hist(mice$weight_g, breaks = seq(16, 32, 1), col = COL["blue"], main = "weight_g: continuous",
       xlab = "grams", ylab = "number of mice")
  barplot(table(factor(mice$responded, levels = 0:1, labels = c("0 = no", "1 = yes"))),
          col = COL["green"], main = "responded: binary", ylab = "number of mice")
  barplot(table(factor(mice$grade, levels = c("I", "II", "III"))), col = COL["red"],
          main = "grade: ordinal (ordered)", ylab = "number of mice")
  barplot(table(mice$treatment), col = COL["purple"], main = "treatment: categorical",
          ylab = "number of mice")
}, width = 12, height = 3)

#' **What you see.** With only 8 mice every panel is rough; that is what small
#' samples look like. Notice that only the first panel has a numeric axis along
#' the bottom: the other three are counts of labels.
#'
#' ## 3. Inventing a population
#'
#' The **population** is every unit you would like to say something about: all
#' mice of this strain, all patients with this disease. A number that describes the
#' whole population is a **[parameter](../../../glossary.md#parameter)**. The two we
#' use most are the population mean and standard deviation,
#'
#' $$\mu = \frac{1}{N}\sum_{j=1}^{N} y_j, \qquad \sigma = \sqrt{\frac{1}{N}\sum_{j=1}^{N} (y_j - \mu)^2}$$
#'
#' where $N$ is the number of units in the population, $y_j$ the value of unit
#' $j$, $\mu$ ("mu") the population mean and $\sigma$ ("sigma") the population
#' [standard deviation](../../../glossary.md#standard-deviation): the typical distance
#' of a value from $\mu$. **Greek letters are the truth**: fixed, and in real life
#' unknown.
#'
#' **What this cell does.** It creates a population of 100,000 mouse weights with
#' true mean 24 g and true SD 2 g, then computes $\mu$ and $\sigma$ from it.
#'
#' **Inputs:** `POP_SIZE`, `TRUE_MEAN`, `TRUE_SD`. **Output:** $\mu$ and $\sigma$
#' of the invented population (close to, not exactly, 24 and 2, because the
#' 100,000 values are random).
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `100_000` | `100000` | a number; Python allows `_` as a thousands separator |
#' | `x.std()` | `sqrt(mean((x - mean(x))^2))` | the SD dividing by $N$ (population formula above) |
#' | `len(x)` | `length(x)` | how many values |

#+ population
POP_SIZE <- 100000
TRUE_MEAN <- 24
TRUE_SD <- 2
population <- rnorm(POP_SIZE, TRUE_MEAN, TRUE_SD)
mu <- mean(population)
sigma <- sqrt(mean((population - mu)^2))  # divides by N: the population formula
cat(sprintf("population size N = %d\n", length(population)))
cat(sprintf("mu    = %.4f  (the true mean)\n", mu))
cat(sprintf("sigma = %.4f  (the true SD)\n", sigma))

#' **What you see.** $\mu$ and $\sigma$ are almost exactly 24 and 2. From now on
#' these are *the truth*, and everything below is about how well a small sample
#' can recover them.
#'
#' Before using any summary, look at the whole population. A
#' **[histogram](../../../glossary.md#histogram)** splits the range of values into
#' intervals (bins) and draws a bar for how many values fall in each.
#'
#' **What this cell does.** It draws a histogram of all 100,000 weights with a red
#' line at $\mu$ and arrows one SD either side. **Output:** one figure.

show_plot("population", function() {
  h <- hist(population, breaks = 60, col = "grey75", border = "white",
            main = "The population: 100,000 mice", xlab = "weight (g)", ylab = "number of mice")
  abline(v = mu, col = COL["red"], lwd = 2)
  top <- max(h$counts)
  arrows(mu, top * 0.55, mu + sigma, top * 0.55, code = 3, length = 0.08, col = COL["red"])
  text(mu + sigma + 0.2, top * 0.55, sprintf("sigma = %.2f g", sigma), col = COL["red"], adj = 0)
  legend("topright", sprintf("true mean mu = %.2f", mu), col = COL["red"], lwd = 2, bty = "n")
})

#' **What you see.** A symmetric bell shape centred on $\mu = 24$ g. Most mice
#' weigh within one $\sigma$ of the mean (22 to 26 g) and very few beyond 30 g. This
#' shape is the [normal distribution](../../../glossary.md#normal-distribution), which
#' F3 introduces properly.
#'
#' ## 4. One sample: a noisy glimpse of the truth
#'
#' A real experiment measures a **sample**: a few units drawn from the
#' population. A number computed from the sample is a
#' **[statistic](../../../glossary.md#statistic)**, and it [estimates](../../../glossary.md#estimate) the matching
#' parameter: the sample mean $\bar y$ estimates $\mu$. **Latin letters are your
#' estimates**: known, but different in every experiment.
#'
#' **What this cell does.** It draws 10 mice at random from the population and
#' computes their mean.
#'
#' **Inputs:** `population`, the sample size `n = 10`. **Output:** the 10 weights,
#' their mean $\bar y$, and the error $\bar y - \mu$.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `rng.choice(pop, 10, replace=False)` | `sample(pop, 10)` | 10 different units picked at random (no unit twice) |
#' | `np.round(x, 1)` | `round(x, 1)` | round for printing |

#+ one_sample
sample10 <- sample(population, 10)
ybar <- mean(sample10)
cat("the 10 weights:", round(sample10, 1), "\n")
cat(sprintf("sample mean ybar = %.3f\n", ybar))
cat(sprintf("error ybar - mu  = %+.3f\n", ybar - mu))

#' **What you see.** $\bar y$ is close to 24 but not equal to it. The error is not
#' a mistake; it is what sampling does. The picture below puts the 10 mice on top
#' of the population.
#'
#' **What this cell does.** It draws the population histogram (as a density, so
#' it shares a scale with the points), the 10 sampled weights as blue dots, the
#' true mean (red) and the sample mean (blue dashed). **Output:** one figure.

show_plot("one_sample", function() {
  h <- hist(population, breaks = 60, plot = FALSE)
  plot(h, freq = FALSE, col = "grey85", border = "white", yaxt = "n",
       ylim = c(0, max(h$density) * 1.4),               # head-room for the legend
       main = "One sample is a noisy glimpse of the population", xlab = "weight (g)",
       ylab = "density")
  points(sample10, rep(0.01, 10), pch = 19, col = COL["blue"], cex = 1.3)
  abline(v = mu, col = COL["red"], lwd = 2)
  abline(v = ybar, col = COL["blue"], lwd = 2, lty = 2)
  legend("topright", c("one sample, n = 10", sprintf("mu = %.2f (truth)", mu),
                       sprintf("ybar = %.2f (estimate)", ybar)),
         col = c(COL["blue"], COL["red"], COL["blue"]), pch = c(19, NA, NA),
         lty = c(NA, 1, 2), lwd = 2, bty = "n")
})

#' ## 5. Samples of different sizes
#'
#' Does a bigger sample give a better answer? Try several sizes.
#'
#' **What this cell does.** For each sample size in the list, it draws a sample,
#' computes its mean, and records the error. A **loop** repeats the same lines
#' once for each value in a list.
#'
#' **Inputs:** the list of sizes 3, 10, 30, 100, 1000. **Output:** a table with one
#' row per size.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `for n in [3, 10]:` + indented lines | `for (n in c(3, 10)) { ... }` | repeat the lines once with `n = 3`, once with `n = 10` |
#' | `rows.append(...)` | `rows[[length(rows) + 1]] <- ...` | add an item to the end of a list |
#' | `pd.DataFrame(rows)` | `do.call(rbind, rows)` | stack the rows into a table |

#+ sizes
rows <- list()
for (n in c(3, 10, 30, 100, 1000)) {
  s <- sample(population, n)
  rows[[length(rows) + 1]] <- data.frame(n = n, sample_mean = mean(s), error = mean(s) - mu)
}
by_size <- do.call(rbind, rows)
show_table(by_size)

#' **What you see.** Every row gives a different answer and none equals $\mu$.
#' The errors *tend* to shrink as $n$ grows, but not in every run: a small sample
#' can land close to the truth by luck (run the cell again and watch the rows
#' change). One run cannot tell a lucky method from a reliable one. For that we
#' must repeat the experiment many times, which is the next section.
#'

#' **What this cell does.** Plots the error of the sample mean (sample mean
#' minus $\mu$) against the sample size, on a log scale. **Output:** a figure.

#+ fig_error_by_n
show_plot("error_by_n", function() {
  plot(by_size$n, by_size$error, type = "o", pch = 19, col = COL["blue"], log = "x", xlab = "sample size n", ylab = "sample mean - mu (g)",
       main = "Bigger samples land closer to the truth"); abline(h = 0)
}, width = 6.5, height = 3.6)

#' **What you see.** Small samples can miss the population mean by a lot, in
#' either direction; by $n = 1{,}000$ the error is tiny. Section 6 turns this
#' single run into a rule by repeating it many times.
#'
#' ## 6. The same experiment, run 1,000 times
#'
#' In real life you do an experiment once. In a simulation you can repeat it as
#' often as you like, and see the whole range of answers it could have given. The
#' collection of $\bar y$ values from many repeats is the
#' **[sampling distribution](../../../glossary.md#sampling-distribution)** of the mean.
#'
#' **What this cell does.** For each of four sample sizes, it repeats the
#' experiment 1,000 times and keeps all 1,000 sample means.
#'
#' **Inputs:** `population`, sizes 3, 10, 30, 100, `N_REPEATS = 1000`.
#' **Output:** a table with, for each $n$, the average of the 1,000 means and
#' their standard deviation.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `[f(x) for _ in range(1000)]` | `replicate(1000, f(x))` | run the same expression 1,000 times and collect the results |
#' | `means = {}` then `means[n] = ...` | `means <- list()` then `means[[as.character(n)]] <- ...` | a dictionary / named list: store results under a name |
#' | `np.std(x, ddof=1)` | `sd(x)` | the sample SD (divides by $n - 1$; F4 explains why) |

#+ repeats
N_REPEATS <- 1000
means <- list()
for (n in c(3, 10, 30, 100)) {
  means[[as.character(n)]] <- replicate(N_REPEATS, mean(sample(population, n)))
}
summary_tab <- data.frame(
  n = as.numeric(names(means)),
  average_of_1000_means = sapply(means, mean),
  SD_of_1000_means = sapply(means, sd),
  sigma_over_sqrt_n = sigma / sqrt(as.numeric(names(means)))
)
show_table(summary_tab)

#' **What you see.** Read the columns one at a time; they answer different
#' questions.
#'
#' - **Average of the 1,000 means** is 24 in every row: the sample mean is right
#'   *on average*, even with $n = 3$. It has no **[bias](../../../glossary.md#bias)**.
#' - **SD of the 1,000 means** shrinks as $n$ grows: bigger samples are more
#'   *precise*. This spread has a name, the
#'   **[standard error](../../../glossary.md#standard-error)** (SE), and it is what
#'   "how much should I trust this number?" means.
#' - The last column is the formula for it, which F4 derives:
#'
#' $$\mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#'
#' where $\sigma$ is the SD of individual values and $n$ the sample size (eq.
#' (0.28)). The simulated and the formula columns agree. Quadrupling $n$ halves
#' the SE.
#'
#' Now look at the four sampling [distributions](../../../glossary.md#distribution) themselves.
#'
#' **What this cell does.** It draws one histogram of the 1,000 means for each
#' sample size, on a shared axis. **Output:** one figure with four panels.

show_plot("sampling_distributions", function() {
  par(mfrow = c(1, 4))
  cols <- COL[c("red", "orange", "green", "blue")]
  br <- seq(min(unlist(means)) - 0.1, max(unlist(means)) + 0.1, length.out = 45)
  for (k in seq_along(means)) {
    m <- means[[k]]
    hist(m, breaks = br, col = cols[k], border = NA,
         main = sprintf("n = %s: SD of means %.2f", names(means)[k], sd(m)),
         xlab = "sample mean (g)", ylab = "experiments (of 1000)")
    abline(v = mu, lwd = 1.5)
  }
}, width = 12, height = 3)

#' **What you see.** All four histograms are centred on $\mu$ (no bias). Their
#' width shrinks as $n$ grows (more precision). With $n = 3$, an experiment can
#' easily miss by 2 g; with $n = 100$ it almost never misses by more than 0.5 g.
#'
#' **Bias and precision are separate.** An estimate can be unbiased and useless
#' (centred on the truth but very wide), or precise and wrong (narrow but centred
#' somewhere else). Problem 1 builds the second case, the dangerous one, because
#' precision looks like credibility.
#'
#' ## 7. The size of the sample matters; the fraction sampled does not
#'
#' Almost everyone's intuition says a sample of 100 from a small population is
#' more trustworthy than 100 from a huge one. Let us test it.
#'
#' **What this cell does.** It builds a small population (2,000 mice) and a big
#' one (2,000,000 mice) with the same mean and SD, draws $n = 100$ from each 600
#' times, and compares the spread of the means.
#'
#' **Inputs:** two populations, `n = 100`, 600 repeats. **Output:** a table with the
#' fraction sampled and the SD of the means for each population.

#+ fraction
small_pop <- rnorm(2000, TRUE_MEAN, TRUE_SD)
big_pop <- rnorm(2000000, TRUE_MEAN, TRUE_SD)
fraction <- data.frame()
for (name in c("small", "big")) {
  pop <- if (name == "small") small_pop else big_pop
  m <- replicate(600, mean(sample(pop, 100)))
  fraction <- rbind(fraction, data.frame(population = name, N = length(pop), n = 100,
                                         fraction_sampled = 100 / length(pop),
                                         SD_of_means = sd(m)))
}
show_table(fraction, digits = 5)

#' **What you see.** One population is 1,000 times bigger. A sample of 100 covers
#' 5% of the small one and 0.005% of the big one, yet the SD of the means is
#' essentially the same (about $\sigma/\sqrt{100} = 0.2$). In theory the small
#' population's value is about 2.5% smaller, because sampling 5% of it without
#' replacement uses up some of its variability: `stats.md` eq. (0.32) gives the
#' correction factor $\sqrt{(N - n)/(N - 1)}$, which is 0.975 for $N = 2{,}000$ and
#' 1.000 for $N = 2{,}000{,}000$. With 600 repeats that small difference is lost in
#' the simulation noise.
#'
#' This is why a poll of 1,000 people works about as well for a small country as
#' for a huge one, and why "we sequenced 90% of the cells in the sample" is not the
#' reassurance it sounds like. What buys precision is $n$, the number of
#' **independent** units, and almost nothing else.
#'

#' **What this cell does.** Draws the 600 sample means from the small (N =
#' 2,000) and the big (N = 2,000,000) population as overlaid histograms.
#' **Output:** a figure.

#+ fig_fraction_sampled
m_small <- replicate(600, mean(sample(small_pop, 100))); m_big <- replicate(600, mean(sample(big_pop, 100)))
show_plot("fraction_sampled", function() {
  b_ <- seq(TRUE_MEAN - 1.6, TRUE_MEAN + 1.6, length.out = 41)
  hist(pmin(pmax(m_small, b_[1]), b_[41]), b_, col = adjustcolor(COL["orange"], 0.6), border = NA, xlab = "mean of a sample of 100", ylab = "repeats",
       main = "Same n, same spread, whatever the population size")
  hist(pmin(pmax(m_big, b_[1]), b_[41]), b_, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE)
  legend("topright", c("sampling 5% of 2,000", "sampling 0.005% of 2,000,000"), fill = adjustcolor(COL[c("orange", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** The two histograms overlap almost perfectly: precision
#' depends on how many units you measure, not on what fraction of the
#' population they are.
#'
#' # Problems
#'
#' Each problem starts with a figure or table that sets it up. Replace every
#' `.___` and run the cell. If a blank is left, the cell prints a
#' reminder instead of an error. The solution is below each problem, commented
#' out; to use it, remove the `# ` at the start of each line.
#'
#' ## Problem 1: Does a bigger sample fix a biased one?
#'
#' Suppose your mice are not chosen at random: without meaning to, you pick from
#' the heaviest 60% (say, the ones easiest to catch are the biggest). The figure
#' shows which part of the population you are sampling from.
#'
#' **What this cell does.** Finds the weight below which 40% of the population
#' lies (the 0.40 [quantile](../../../glossary.md#quantile)) and draws the population histogram in two colours:
#' the lighter 40% that this sampling frame never reaches, and the heavier 60%
#' it samples from, with the true mean $\mu$ marked. **Output:** a figure.

#+ biased_frame
cut <- quantile(population, 0.40)            # 40% of mice are lighter than this
show_plot("biased_frame", function() {
  h <- hist(population, breaks = 60, plot = FALSE)
  plot(h, col = ifelse(h$mids > cut, COL["orange"], "grey80"), border = "white",
       main = "A biased sampling frame", xlab = "weight (g)", ylab = "number of mice")
  abline(v = mu, col = COL["red"], lwd = 2)
  legend("topleft", c("never sampled", "the heaviest 60%: what you sample", sprintf("mu = %.2f", mu)),
         fill = c("grey80", COL["orange"], NA), border = NA, col = c(NA, NA, COL["red"]),
         lwd = c(NA, NA, 2), bty = "n")
})

#' **Your task.** Complete the loop so that, for each $n$, it computes the mean of
#' a *random* sample of the whole population and of a sample taken only from the
#' heaviest 60%.
#'
#' **Hints.** The heavy mice are `population[population > cut]` in both languages.
#' A random sample of size `n` is `sample(x, n)`.
#'
#' **What you should see.** Both columns settle down as $n$ grows, but the biased
#' column settles on the wrong number, about 1.3 g too heavy.

#+ problem1
exercise({
  heavy <- population[population > .___]
  rows <- list()
  for (n in c(10, 100, 1000, 10000)) {
    fair <- mean(sample(population, n))
    biased <- mean(sample(.___, n))
    rows[[length(rows) + 1]] <- data.frame(n = n, random = fair, heaviest_60pct = biased)
  }
  show_table(do.call(rbind, rows))
  cat(sprintf("truth mu = %.3f\n", mu))
})
## SOLUTION (uncomment to check)
# heavy <- population[population > cut]
# rows <- list()
# for (n in c(10, 100, 1000, 10000)) {
#   fair <- mean(sample(population, n))
#   biased <- mean(sample(heavy, n))
#   rows[[length(rows) + 1]] <- data.frame(n = n, random = fair, heaviest_60pct = biased)
# }
# show_table(do.call(rbind, rows))
# cat(sprintf("truth mu = %.3f\n", mu))

#' **Explanation.** The random column converges on $\mu$. The biased column
#' converges just as tightly, on the wrong number. More data makes a biased
#' estimate *more precisely wrong*, and so gives you more confidence in a false
#' answer. The sample size fixes **noise**; it does nothing about **bias**. How
#' you choose units matters more than how many you choose, which is why
#' [randomisation](../../../glossary.md#randomisation) is the most valuable single
#' step in an experiment (Topic 1).
#'
#' ## Problem 2: The median and a typo
#'
#' Here are 20 weights from the population as a dot plot. Now suppose one of them
#' was typed as 240 instead of 24.0 (a misplaced decimal point).
#'
#' **What this cell does.** Draws a clean random sample of 20 mice from the
#' population and marks its mean and median on a dot plot. **Output:** a
#' figure; the typo is introduced next.

#+ problem2_setup
clean <- sample(population, 20)
show_plot("clean_sample", function() {
  stripchart(clean, pch = 19, col = COL["blue"], main = "20 clean weights", xlab = "weight (g)")
  abline(v = mean(clean), col = COL["red"], lwd = 2)
  abline(v = median(clean), col = COL["orange"], lwd = 2, lty = 2)
  legend("topleft", c(sprintf("mean %.2f", mean(clean)), sprintf("median %.2f", median(clean))),
         col = c(COL["red"], COL["orange"]), lty = c(1, 2), lwd = 2, bty = "n")
}, height = 2.2)

#' The **[median](../../../glossary.md#median)** is the middle value after sorting
#' (for an even count, the average of the two middle values). Unlike the mean it
#' uses only the *order* of the values.
#'
#' **Your task.** Add the typo (240) to the sample, then compute the mean, median
#' and SD of both versions.
#'
#' **Hints.** Adding a value to the end: `c(x, 240)`.
#' Median: `median(x)`. Sample SD: `sd(x)`.
#'
#' **What you should see.** The mean jumps by about 10 g, the SD by much more,
#' and the median hardly moves.

#+ problem2
exercise({
  dirty <- c(clean, .___)
  tab <- data.frame(
    data = c("clean (n = 20)", "with the typo (n = 21)"),
    mean = c(mean(clean), mean(dirty)),
    median = c(median(clean), .___),
    SD = c(sd(clean), sd(dirty))
  )
  show_table(tab, digits = 2)
})
## SOLUTION (uncomment to check)
# dirty <- c(clean, 240)
# tab <- data.frame(
#   data = c("clean (n = 20)", "with the typo (n = 21)"),
#   mean = c(mean(clean), mean(dirty)),
#   median = c(median(clean), median(dirty)),
#   SD = c(sd(clean), sd(dirty))
# )
# show_table(tab, digits = 2)

#' **Explanation.** One wrong value moves the mean by roughly $(240 - 24)/21
#' \approx 10$ g, because the mean adds up every value. The median moves by at
#' most half a gap between neighbouring values: it is **robust**. The SD moves
#' most of all, because it *squares* distances from the mean (F4), so a single
#' [outlier](../../../glossary.md#outlier) inflates your uncertainty even more than your estimate.
#'
#' This is why you always plot data before analysing it (Topic 3). The median is
#' not "better" than the mean; it answers a different question (a typical value
#' rather than an average).
#'
#' ## Problem 3: What is the unit?
#'
#' For each study below, decide what one row of the analysis table should be, and
#' so what $n$ is. The table shows the designs; the big numbers are tempting.
#'
#' **What this cell does.** Builds a small table of five study designs and the
#' number of rows each produces in the raw data. **Output:** a table; the
#' question is which of these numbers is $n$.

#+ problem3_setup
designs <- data.frame(
  study = c("A: 6 mice per group, one blood sample each",
            "B: 6 mice per group, 20 cells imaged per mouse",
            "C: 3 flasks per condition, each split into 3 wells",
            "D: 200 patients, one biopsy each, 20,000 genes measured",
            "E: 4 patients, 5,000 single cells sequenced per patient"),
  rows_in_raw_data = c(6, 120, 9, 200 * 20000, 20000)
)
show_table(designs)

#' **Your task.** Fill in $n$ (per group or condition, for A to C; in total, for D
#' and E): the number of *independent units*.
#'
#' **Hint.** The unit is what was randomised, or what varies independently.
#' Everything measured inside one unit is a sub-sample of it.
#'
#' **What you should see.** `Correct` printed. If not, the message shows your
#' answer next to the expected one.

#+ problem3
exercise({
  n_units <- c(.___, .___, .___, .___, .___)   # studies A, B, C, D, E
  check(n_units, c(6, 6, 3, 200, 4), what = "n for A-E")
})
## SOLUTION (uncomment to check)
# n_units <- c(6, 6, 3, 200, 4)
# check(n_units, c(6, 6, 3, 200, 4), what = "n for A-E")

#' **Explanation.**
#'
#' - **A:** 6 mice, one value each: $n = 6$.
#' - **B:** 120 cells, but cells share a mouse; average them to 6 mouse values:
#'   $n = 6$.
#' - **C:** wells are technical replicates of their flask: $n = 3$.
#' - **D:** the 20,000 genes are *variables*, not units: $n = 200$, and there are
#'   20,000 tests, which is a [multiple testing](../../../glossary.md#multiple-testing)
#'   problem (Topic 8).
#' - **E:** 20,000 cells from 4 people: $n = 4$. This is the single-cell trap
#'   (Topic 21), a [pseudoreplication](../../../glossary.md#pseudoreplication) problem.
#'
#' In D and E the big number is tempting and in both it is not $n$. They lead to
#' different problems with opposite fixes.
#'
#' ## What to take away
#'
#' 1. A **unit** is the thing that varies independently. Counting sub-samples as
#'    units (pseudoreplication) is the most common fatal error in biology.
#' 2. **Greek letters are the truth** ($\mu$, $\sigma$); Latin letters are your
#'    estimates ($\bar y$, $s$).
#' 3. A sample mean is **unbiased but noisy**: every experiment gives a different
#'    answer, and its spread across repeats is the **standard error**,
#'    $\sigma/\sqrt{n}$.
#' 4. A larger $n$ reduces **noise**. It does nothing about **bias**.
#' 5. What matters is the **size** of the sample, not the fraction of the
#'    population it covers.
#'
#' **Next:** [F2 Probability basics](F2_probability_basics.nb.html) turns
#' "how often" into numbers you can calculate with.
