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
#' ## Where we start
#'
#' A lab weighs 8 mice. What it wants to know is not the weight of those 8 mice,
#' but the weight of mice of that strain in general. The 8 mice are the
#' **sample**. All the mice the lab cares about are the **population**. The
#' whole of statistics is about that gap: how much can a few measurements tell
#' you about everything you did not measure?
#'
#' In real research you never see the population. In this notebook we cheat:
#' we make up a population on the computer, so we know the true answer, and
#' then we take samples from it and watch how close they get. Almost every
#' later module repeats this trick.
#'
#' Along the way you learn the first pieces of R: how to store a value under a
#' name, what kinds of values there are, and how to repeat a step.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a [variable](../../../glossary.md#variable), a [unit](../../../glossary.md#unit), and what $n$ counts | names, values and types (`numeric`, `integer`, `character`, `logical`) |
#' | the types of variable and what arithmetic each allows | vectors (`c()`) and a table (`data.frame`) |
#' | [population](../../../glossary.md#population) vs [sample](../../../glossary.md#sample); [parameter](../../../glossary.md#parameter) vs [statistic](../../../glossary.md#statistic) | random numbers (`stats::rnorm`, `sample`) |
#' | [bias](../../../glossary.md#bias) vs precision; why the sample *size*, not the *fraction*, matters | `for` loops: repeating a step |
#' | many cells from one mouse are still one mouse (a SuperPlot) | your first figures with base R graphics |
#'
#' ## How to use this notebook
#'
#' Read it top to bottom; every result is already shown. To run a chunk in
#' RStudio, click the green triangle at its top right (or press
#' Ctrl+Shift+Enter inside it). Each chunk has a short note above it (what it
#' does) and below it (what you see). Figures are also saved to
#' `results/r/F1_variables_populations_samples/`.
#'
#' The **problems** at the end have blanks, `.___`. Replace each blank with the
#' right code and run the chunk. The worked solution is in the comment under it.

#' ## 0. Setup
#'
#' R comes with many functions built in. They are grouped into **packages**.
#' A few packages are always loaded: **base** (the core of the language, such
#' as `mean` and `length`), **stats** (random numbers and statistics, such as
#' `rnorm` and `sd`), **graphics** (figures, such as `hist`) and **utils**.
#'
#' In this course every function that does not come from base R is written
#' with its package name in front, joined by two colons: `stats::sd(x)` is the
#' function `sd` from the package stats. R would find `sd` without the prefix,
#' but the prefix tells *you* where each tool lives, and later, when we use
#' packages you install, it is the safest way to call them.
#'
#' The first lines of the chunk find the course folder and load the course's
#' small helper file, `statsR/course.R`. It creates one object, `course`, that
#' holds a few helpers: `course$show_plot()` displays and saves a figure,
#' `course$show_table()` prints a table. You do not need to follow the folder
#' search yet; Foundations 4 explains it.
#'
#' The last line fixes the **seed** of the random number generator. With the
#' same seed you get the same "random" numbers every time you run the
#' notebook, so the text and the results always agree. Change the seed and
#' every number changes, but every conclusion stays the same.

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)

course$setup("F1_variables_populations_samples")
set.seed(1)                          # random numbers, seed 1

#' ## 1. A name for a value
#'
#' Before we can measure anything we need somewhere to put the measurement. In
#' R you store a value under a **name** with `<-` (an arrow pointing at the
#' name). This is called an **assignment**. Read `weight <- 23.4` as "weight
#' is now 23.4".
#'
#' Every value has a **type**, and the type decides what you can do with it.
#' Four types cover almost everything in this course:
#'
#' | R type | Example | In statistics this is... |
#' |---|---|---|
#' | `integer` (whole number) | `8L` | a count: number of mice, number of reads |
#' | `numeric` (decimal number) | `23.4` | a measurement: weight, expression level |
#' | `character` (text) | `"drug"` | a label: group, [genotype](../../../glossary.md#genotype), tissue |
#' | `logical` (TRUE or FALSE) | `TRUE` | a yes/no answer: responded, mutated |
#'
#' The `L` in `8L` tells R you mean a whole number; a plain `8` is stored as a
#' decimal number. The base function `class()` tells you the type of any
#' value, and `print()` writes values out.

#+ types
n_mice <- 8L                 # integer: a whole number
weight <- 23.4               # numeric: a number with a decimal point
group <- "drug"              # character: text goes inside quotes
responded <- TRUE            # logical: TRUE or FALSE (all capitals)

print(c(n_mice = class(n_mice), weight = class(weight),
        group = class(group), responded = class(responded)))

#' **What you see.** Each name with the type of its value. This matters more
#' than it looks. The type of a value in R mirrors the type of a variable in
#' statistics, and Section 4 shows that the type decides which summaries make
#' sense.
#'
#' Arithmetic works on numbers as you would expect. `^` multiplies a number by
#' itself: `weight^2` is `weight * weight`.

#+ arithmetic
total_weight <- weight * n_mice
print(total_weight)
print(weight^2)
print(n_mice / 2)

#' ## 2. Many values: vectors
#'
#' One weight is not data. To study variation we need many values together.
#' In R a **vector** holds several values of the same type, in order. You make
#' one with `c()` ("combine"). Arithmetic on a vector works on every element
#' at once, which is what we want for measurements.
#'
#' The first summary anyone computes is the **[mean](../../../glossary.md#mean)**.
#' For $n$ values $y_1, \dots, y_n$ it is
#'
#' $$\bar y = \frac{1}{n}\sum_{i=1}^{n} y_i$$
#'
#' where $\bar y$ ("y-bar") is the mean, $y_i$ is the value of unit $i$, and
#' $\sum_{i=1}^{n}$ means "add up the values for $i = 1$ to $n$". So: add them
#' all up and divide by how many there are.
#'
#' | R | Meaning |
#' |---|---|
#' | `c(23.4, 25.1)` | a vector of two values |
#' | `length(x)` | how many values are in `x` |
#' | `sum(x)`, `mean(x)` | the total, and the mean (both base R) |
#' | `x[1]` | the first value (R counts from 1; Python counts from 0) |
#' | `round(x, 3)` | round to 3 decimal places |

#+ vectors
weights <- c(23.4, 25.1, 22.8, 24.9, 26.2, 23.7, 21.9, 24.4)

print(weights)
print(weights[1])
print(length(weights))
print(round(sum(weights) / length(weights), 3))   # the formula
print(round(mean(weights), 3))                     # the built-in function
print(weights / 1000)                              # maths on every value at once

#' **What you see.** The mean computed from the formula (sum divided by $n$)
#' and the mean from `mean()` are the same number. Dividing the whole vector by
#' 1000 divided every element: that is what makes vectors useful.
#'
#' ## 3. A table: one row per unit, one column per variable
#'
#' Real data has more than one measurement per mouse. We keep them together in
#' a **table**: **one row per unit** (here, a mouse) and **one column per
#' variable** (something measured or recorded). Almost every biological
#' dataset can be laid out this way. In R a table is a `data.frame`, built from
#' named columns.
#'
#' Instead of typing values, we now let the random number generator invent
#' them.
#'
#' | R | Meaning |
#' |---|---|
#' | `stats::rnorm(8, 24, 2)` | 8 random numbers from a bell curve with mean 24 and spread 2 |
#' | `stats::rbinom(8, 1, 0.5)` | 8 random 0s and 1s (each 1 with [probability](../../../glossary.md#probability) 0.5) |
#' | `sample(c("I", "II", "III"), 8, replace = TRUE)` | pick 8 labels at random (base R) |
#' | `rep("control", 4)` | repeat a value 4 times |
#' | `paste0("m", 1:8)` | glue text to numbers: "m1", ..., "m8"; `1:8` is 1, 2, ..., 8 |
#' | `data.frame(a = ..., b = ...)` | a table with columns named `a` and `b` |

#+ table
treatment <- c(rep("control", 4), rep("drug", 4))

mice <- data.frame(
  mouse = paste0("m", 1:n_mice),
  treatment = treatment,
  weight_g = round(stats::rnorm(n_mice, 24, 2), 1),
  marker = round(stats::rnorm(n_mice, 12, 1.5), 1),
  responded = stats::rbinom(n_mice, 1, 0.5),         # 0 = no, 1 = yes
  grade = sample(c("I", "II", "III"), n_mice, replace = TRUE)
)
course$show_table(mice)

#' **What you see.** Eight rows, one per mouse. The unit is the mouse, so the
#' sample size is $n = 8$.
#'
#' Deciding what the unit is turns out to be one of the most important
#' decisions in an experiment. We come back to it in Section 8 with a picture.
#'
#' ## 4. The type of a variable decides what arithmetic makes sense
#'
#' Look at the columns again. Each one holds a different type of variable, and
#' the type decides which summaries mean something:
#'
#' | Column | Type | Average it? | Why |
#' |---|---|---|---|
#' | `weight_g`, `marker` | [continuous](../../../glossary.md#continuous-variable) | yes | any value in a range; differences mean something |
#' | `responded` | [binary](../../../glossary.md#binary-variable) | yes | coded 0/1, so the mean is the proportion of 1s |
#' | `grade` | [ordinal](../../../glossary.md#ordinal-variable) | careful | ordered, but is III minus II the same step as II minus I? |
#' | `treatment` | [categorical](../../../glossary.md#categorical-variable) | no | labels, not amounts |
#'
#' The binary row follows from the formula for the mean. If every $y_i$ is 0
#' or 1, the sum $\sum y_i$ just counts the 1s, so $\bar y$ is the
#' **proportion** of 1s (eqs. (0.1) and (0.2) in `stats.md`).
#'
#' | R | Meaning |
#' |---|---|
#' | `mice$responded` | one column of the table |
#' | `table(x)` | how many times each value appears (base R) |
#' | `sprintf("%.3f", x)` | the number `x` as text, rounded to 3 decimals |
#' | `cat(...)` | write text out; `"\n"` starts a new line |

#+ binary
responded <- mice$responded
cat(sprintf("mean of responded     = %.3f\n", mean(responded)))
cat(sprintf("number of 1s / n_mice = %d / %d = %.3f\n",
            sum(responded), n_mice, sum(responded) / n_mice))
cat("\nhow many mice in each grade:\n")
print(table(mice$grade))

#' **What you see.** The two numbers are the same: the mean of a 0/1 variable
#' *is* a proportion. That small fact lets yes/no [outcomes](../../../glossary.md#outcome)
#' use the same tools as measurements ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13).
#'
#' The categorical case is where software can mislead you. If `treatment` had
#' been coded 1 and 2 instead of "control" and "drug", R would happily report
#' an "average treatment" of 1.5 and never warn you.
#'
#' Each type also has its own picture. Continuous values go in a
#' [histogram](../../../glossary.md#histogram): the range is cut into intervals
#' (bins) and each bar shows how many values fall in one interval. Labels go in
#' a bar chart of counts. Here are the four types side by side.
#'
#' | R | Meaning |
#' |---|---|
#' | `graphics::par(mfrow = c(1, 4))` | split the figure into 1 row of 4 panels |
#' | `graphics::hist(x, breaks = ...)` | a histogram |
#' | `graphics::barplot(counts)` | bars of the given heights |
#' | `factor(x, levels = ...)` | labels with a fixed order, so empty groups still get a bar |
#' | `course$show_plot("name", function() {...})` | draw the figure, show it and save it as `name.png` |
#'
#' `function() { ... }` packs the drawing code up so `course$show_plot` can
#' run it twice: once into the saved file and once onto the page. F2 explains
#' functions properly.

#+ fig_types
course$show_plot("variable_types", function() {
  graphics::par(mfrow = c(1, 4))
  graphics::hist(mice$weight_g, breaks = 18:30, col = "#2166ac",
                 main = "weight_g: continuous", xlab = "grams",
                 ylab = "number of mice")
  graphics::barplot(table(factor(mice$responded, levels = c(0, 1))),
                    names.arg = c("0 = no", "1 = yes"), col = "#1b7837",
                    main = "responded: binary", ylab = "number of mice")
  graphics::barplot(table(factor(mice$grade, levels = c("I", "II", "III"))),
                    col = "#b2182b", main = "grade: ordinal",
                    ylab = "number of mice")
  graphics::barplot(table(mice$treatment), col = "#762a83",
                    main = "treatment: categorical", ylab = "number of mice")
}, width = 12, height = 3.2)

#' **What you see.** With only 8 mice every panel is rough; that is what small
#' samples look like. Only the first panel has numbers along the bottom. The
#' other three count labels.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.1", "0.2")

#' ## 5. Inventing a population
#'
#' So far we have 8 mice. The lab's real question is about all mice of the
#' strain, the **population**. A number that describes the whole population is
#' a **parameter**. The two we use most are the population mean and the
#' population [standard deviation](../../../glossary.md#standard-deviation):
#'
#' $$\mu = \frac{1}{N}\sum_{j=1}^{N} y_j, \qquad \sigma = \sqrt{\frac{1}{N}\sum_{j=1}^{N} (y_j - \mu)^2}$$
#'
#' where $N$ is the number of units in the population, $y_j$ the value of unit
#' $j$, $\mu$ ("mu") the population mean and $\sigma$ ("sigma") the population
#' standard deviation. $\sigma$ is the typical distance of a value from $\mu$:
#' square each distance, average the squares, take the square root.
#'
#' A useful rule for reading formulas: **Greek letters are the truth**. They
#' are fixed numbers, and in real life you never know them.
#'
#' Here we make a population of 100,000 mouse weights with true mean 24 g and
#' true SD 2 g. Names written in CAPITALS are a convention for "settings that
#' do not change". R's own `stats::sd()` divides by $N - 1$ (F4 explains
#' why), so for the population formula we write $\sigma$ out in full.

#+ population
POPULATION_SIZE <- 100000
TRUE_MEAN <- 24
TRUE_SD <- 2

population <- stats::rnorm(POPULATION_SIZE, TRUE_MEAN, TRUE_SD)
mu <- mean(population)
sigma <- sqrt(mean((population - mu)^2))     # the population formula, divides by N

cat(sprintf("population size N = %s\n", format(length(population), big.mark = ",")))
cat(sprintf("mu    = %.4f  (the true mean)\n", mu))
cat(sprintf("sigma = %.4f  (the true SD)\n", sigma))

#' **What you see.** $\mu$ and $\sigma$ are almost exactly 24 and 2 (not
#' exactly, because the 100,000 values are themselves random). From now on
#' these two numbers are *the truth*. Everything below asks how well a small
#' sample can find them.
#'
#' Before trusting any summary, look at all the values. This histogram uses
#' the same `hist` call as before, plus a vertical line at $\mu$
#' (`graphics::abline`) and an arrow one SD wide (`graphics::arrows`).

#+ fig_population
course$show_plot("population", function() {
  graphics::hist(population, breaks = 60, col = "#bdbdbd", border = "white",
                 main = "The population: 100,000 mice", xlab = "weight (g)",
                 ylab = "number of mice")
  graphics::abline(v = mu, col = "#b2182b", lwd = 2)
  arrow_height <- 3000
  graphics::arrows(mu, arrow_height, mu + sigma, arrow_height, code = 3,
                   length = 0.08, col = "#b2182b")
  graphics::text(mu + sigma + 0.2, arrow_height, sprintf("sigma = %.2f g", sigma),
                 pos = 4, col = "#b2182b")
  graphics::legend("topleft", legend = sprintf("true mean mu = %.2f", mu),
                   col = "#b2182b", lwd = 2, bty = "n")
})

#' **What you see.** A symmetric bell shape centred on $\mu = 24$ g. Most mice
#' weigh within one $\sigma$ of the mean (22 to 26 g), and very few weigh more
#' than 30 g. This shape is the
#' [normal distribution](../../../glossary.md#normal-distribution), which F3
#' introduces properly.
#'
#' ## 6. One sample: a noisy glimpse of the truth
#'
#' Now we play the lab. A real experiment does not see the population; it
#' measures a **sample**, a few units drawn from it. A number computed from the
#' sample is a **statistic**, and it [estimates](../../../glossary.md#estimate)
#' the matching parameter: the sample mean $\bar y$ estimates $\mu$. The
#' partner rule to the one above: **Latin letters are your estimates**. You
#' know them, but they change from experiment to experiment.
#'
#' `sample(population, 10)` picks 10 different mice at random (no mouse twice).

#+ one_sample
sample_10 <- sample(population, 10)
ybar <- mean(sample_10)

print(round(sample_10, 1))
cat(sprintf("sample mean ybar = %.3f\n", ybar))
cat(sprintf("error ybar - mu  = %+.3f\n", ybar - mu))

#' **What you see.** $\bar y$ is close to 24 but not equal to it. The error is
#' not a mistake. It is what sampling does: a different 10 mice give a
#' different mean. The figure puts the 10 mice on top of the population.
#' `freq = FALSE` rescales the histogram so its area is 1, which lets us draw
#' the 10 points on the same picture.

#+ fig_one_sample
course$show_plot("one_sample", function() {
  graphics::hist(population, breaks = 60, freq = FALSE, col = "#e0e0e0",
                 border = "white", main = "One sample is a noisy glimpse of the population",
                 xlab = "weight (g)", ylab = "density", yaxt = "n", ylim = c(0, 0.3))
  graphics::points(sample_10, rep(0.01, 10), pch = 19, col = "#2166ac", cex = 1.4)
  graphics::abline(v = mu, col = "#b2182b", lwd = 2)
  graphics::abline(v = ybar, col = "#2166ac", lwd = 2, lty = 2)
  graphics::legend("topleft", bty = "n", lwd = c(NA, 2, 2), pch = c(19, NA, NA),
                   lty = c(NA, 1, 2), col = c("#2166ac", "#b2182b", "#2166ac"),
                   legend = c("one sample, n = 10",
                              sprintf("mu = %.2f (truth)", mu),
                              sprintf("ybar = %.2f (estimate)", ybar)))
})

#' ## 7. Repeating a step with a loop
#'
#' One sample gave one answer. The obvious next question: would a bigger
#' sample give a better answer? To find out we need to run the same steps for
#' several sample sizes. Typing them out five times would work, but a **loop**
#' does it for us.
#'
#' ```r
#' for (i in 1:3) {
#'   ...lines...
#' }
#' ```
#'
#' runs the lines inside the braces three times: once with `i = 1`, once with
#' `i = 2`, once with `i = 3`. Before the loop we make an empty vector with
#' `numeric(5)` (five zeros) and the loop fills in one element each time
#' round. `seq_along(sizes)` gives 1, 2, ..., one number per element of
#' `sizes`.

#+ sizes
sizes <- c(3, 10, 30, 100, 1000)
sample_means <- numeric(length(sizes))

for (i in seq_along(sizes)) {
  one_sample <- sample(population, sizes[i])
  sample_means[i] <- mean(one_sample)
}

by_size <- data.frame(n = sizes, sample_mean = sample_means, error = sample_means - mu)
course$show_table(by_size)

#' **What you see.** Every row gives a different answer and none equals $\mu$.
#' The errors *tend* to shrink as $n$ grows, but not in every row: a small
#' sample can land close to the truth by luck. A single run cannot tell a lucky
#' method from a reliable one.

#+ fig_error_by_n
course$show_plot("error_by_n", function() {
  graphics::plot(by_size$n, by_size$error, type = "b", log = "x", pch = 19,
                 col = "#2166ac", xlab = "sample size n (log scale)",
                 ylab = "sample mean - mu (g)",
                 main = "One run at each size: errors tend to shrink")
  graphics::abline(h = 0)
}, width = 6.5, height = 3.6)

#' To tell luck from reliability we must repeat the whole experiment many
#' times at each size. That needs a loop inside a loop: the outer loop runs
#' over sample sizes, the inner loop repeats the experiment 1,000 times.
#'
#' The collection of 1,000 sample means at one size is the
#' **[sampling distribution](../../../glossary.md#sampling-distribution)** of the
#' mean. It shows every answer the experiment could have given, and how often.
#'
#' `means_by_size` is a **list**: unlike a vector, a list can hold whole
#' vectors as its elements. `means_by_size[["10"]]` will hold the 1,000 means
#' for $n = 10$ (list elements are named with text, hence `as.character(n)`).

#+ repeats
N_REPEATS <- 1000
means_by_size <- list()

for (n in c(3, 10, 30, 100)) {
  means <- numeric(N_REPEATS)
  for (r in 1:N_REPEATS) {
    means[r] <- mean(sample(population, n))
  }
  means_by_size[[as.character(n)]] <- means
}

n_values <- c(3, 10, 30, 100)
summary_table <- data.frame(
  n = n_values,
  average_of_means = sapply(means_by_size, mean),
  sd_of_means = sapply(means_by_size, stats::sd),
  sigma_over_sqrt_n = sigma / sqrt(n_values),
  row.names = NULL                    # number the rows 1, 2, ...
)
course$show_table(summary_table)

#' `sapply(means_by_size, mean)` applies `mean` to every element of the list
#' and returns the answers as one vector: a short way to write a loop.
#'
#' **What you see.** Read the columns one at a time; they answer different
#' questions.
#'
#' - **average_of_means** is 24 in every row. The sample mean is right *on
#'   average*, even with $n = 3$. It has no **bias**.
#' - **sd_of_means** shrinks as $n$ grows. Bigger samples are more *precise*.
#'   This spread has a name, the
#'   **[standard error](../../../glossary.md#standard-error)** (SE). It is the
#'   answer to "how much should I trust this number?"
#' - The last column is a formula for it, which F4 derives:
#'
#' $$\mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#'
#' where $\sigma$ is the SD of single values and $n$ the sample size
#' (`stats.md` eq. (0.28)). The simulated column and the formula agree.
#' Because of the square root, four times as many mice only halves the SE.
#'
#' The four sampling [distributions](../../../glossary.md#distribution) side by side make this visible.

#+ fig_sampling_distributions
course$show_plot("sampling_distributions", function() {
  graphics::par(mfrow = c(1, 4))
  colours <- c("#b2182b", "#e08214", "#1b7837", "#2166ac")
  for (k in 1:4) {
    means <- means_by_size[[k]]
    graphics::hist(means, breaks = seq(19, 29, by = 0.2), col = colours[k],
                   border = "white", xlim = c(19.5, 28.5), ylim = c(0, 220),
                   main = sprintf("n = %d: SD of means %.2f", n_values[k], stats::sd(means)),
                   xlab = "sample mean (g)", ylab = "experiments (of 1000)")
    graphics::abline(v = mu, lwd = 1.5)
  }
}, width = 12, height = 3.2)

#' **What you see.** All four histograms are centred on $\mu$ (no bias), and
#' they get narrower as $n$ grows (more precision). With $n = 3$ an experiment
#' can easily miss by 2 g; with $n = 100$ it almost never misses by more than
#' 0.5 g.
#'
#' **Bias and precision are different things.** An estimate can be unbiased
#' but useless (centred on the truth, very wide), or precise but wrong
#' (narrow, centred somewhere else). Problem 1 builds the second case. It is
#' the dangerous one, because a narrow answer looks trustworthy.
#'

#+ watch_sampling
# Watch the sampling distribution build up, one experiment at a time.
course$show_animation("sampling_distribution")

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.28")

#' ## 8. What is $n$? One mouse, many cells
#'
#' The SE formula says precision grows with $n$. That makes it tempting to
#' make $n$ large cheaply: image 20 cells from each mouse and count 160 cells
#' instead of 8 mice. Does that buy precision?
#'
#' Cells from the same mouse share that mouse's genes, diet and cage. They are
#' more alike than cells from different mice, so they are not independent
#' copies of the experiment. The unit that varies independently, the one the
#' treatment was given to, is the mouse. Counting the 160 cells as 160
#' [independent observations](../../../glossary.md#independence-of-observations) is called
#' [pseudoreplication](../../../glossary.md#pseudoreplication), and it is one
#' of the most common errors in published biology.
#'
#' A **SuperPlot** (Lord et al. 2020) makes the problem visible. It shows
#' every cell as a small dot, coloured by the mouse it came from, and puts
#' each mouse's average on top as a large dot. You see both levels at once:
#' the cells, and the mice they belong to.
#'
#' The chunk below simulates the experiment: each mouse has its own true level
#' (mice differ, SD 1.5), and each cell varies around its mouse's level
#' (SD 1). There is no drug effect at all. `rep(x, each = 20)` repeats each
#' value 20 times.

#+ cells
CELLS_PER_MOUSE <- 20
mouse_level <- stats::rnorm(n_mice, 10, 1.5)          # each mouse's own true level
cell_mouse <- rep(1:n_mice, each = CELLS_PER_MOUSE)
cell_value <- mouse_level[cell_mouse] + stats::rnorm(n_mice * CELLS_PER_MOUSE, 0, 1)
cell_group <- rep(treatment, each = CELLS_PER_MOUSE)

cells <- data.frame(mouse = cell_mouse, group = cell_group, value = cell_value)
mouse_means <- stats::aggregate(value ~ mouse + group, data = cells, FUN = mean)

cat("rows in the cell table: ", nrow(cells), "\n")
cat("rows in the mouse table:", nrow(mouse_means), "\n")
course$show_table(mouse_means)

#' `stats::aggregate(value ~ mouse + group, data = cells, FUN = mean)` splits
#' the cell table into one piece per mouse and reduces each piece to its mean.
#' The `~` is R's formula sign; read it as "value, by mouse and group". The
#' result is the table we should analyse, with one row per unit.
#'
#' Now the SuperPlot. Small points are cells (spread sideways a little so they
#' do not sit on top of each other); large outlined points are the mouse
#' averages.

#+ fig_superplot
mouse_colours <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                   "#66a61e", "#e6ab02", "#a6761d", "#666666")
group_position <- c(control = 0, drug = 1)

course$show_plot("superplot", function() {
  graphics::plot(NA, xlim = c(-0.5, 1.5), ylim = range(cells$value),
                 xaxt = "n", xlab = "", ylab = "marker level",
                 main = "SuperPlot: 160 cells, but only 8 mice")
  graphics::axis(1, at = c(0, 1), labels = c("control", "drug"))
  for (m in 1:n_mice) {
    one_mouse <- cells[cells$mouse == m, ]
    x_centre <- group_position[[one_mouse$group[1]]]
    x_jitter <- x_centre + stats::runif(nrow(one_mouse), -0.25, 0.25)
    graphics::points(x_jitter, one_mouse$value, pch = 19, cex = 0.6,
                     col = grDevices::adjustcolor(mouse_colours[m], 0.5))
    graphics::points(x_centre + ((m - 1) %% 4 - 1.5) * 0.08,
                     mouse_means$value[mouse_means$mouse == m],
                     pch = 21, cex = 2.4, bg = mouse_colours[m], col = "black")
  }
}, width = 5.5, height = 4.2)

#' `grDevices::adjustcolor(colour, 0.5)` makes a colour half see-through, and
#' `%%` is the remainder after division, used here only to spread the large
#' dots sideways.
#'
#' **What you see.** The cells of each mouse form a cloud around their own
#' mouse's level. The clouds of different mice sit at different heights. That
#' is the point: the variation that decides whether the drug did anything is
#' the variation *between mice*, and there are only 4 mice per group. 160 cells
#' make the plot look crowded with evidence, but the evidence is 8 large dots.
#'
#' ## 9. The size of the sample matters; the fraction sampled does not
#'
#' Having settled what $n$ counts, one more surprise about it. Almost
#' everyone's intuition says that 100 mice from a small colony tell you more
#' than 100 mice from a huge one, because you have seen a bigger share. Let us
#' test that with the same loop pattern as in Section 7.
#'
#' Below, a small population (2,000 mice) and a big one (2,000,000) have the
#' same mean and SD. From each we draw $n = 100$ mice, 600 times.

#+ fraction
small_population <- stats::rnorm(2000, TRUE_MEAN, TRUE_SD)
big_population <- stats::rnorm(2000000, TRUE_MEAN, TRUE_SD)

means_small <- numeric(600)
means_big <- numeric(600)
for (r in 1:600) {
  means_small[r] <- mean(sample(small_population, 100))
  means_big[r] <- mean(sample(big_population, 100))
}

fraction <- data.frame(
  population = c("small", "big"),
  N = c(length(small_population), length(big_population)),
  fraction_sampled = c(100 / length(small_population), 100 / length(big_population)),
  sd_of_600_means = c(stats::sd(means_small), stats::sd(means_big))
)
course$show_table(fraction, digits = 5)

#' **What you see.** One population is 1,000 times bigger. A sample of 100
#' covers 5% of the small one and 0.005% of the big one, yet the spread of the
#' means is about the same in both: close to $\sigma/\sqrt{100} = 0.2$.
#'
#' In theory the small population's spread is slightly smaller, because
#' sampling 5% of it without replacement uses up a little of its variation.
#' `stats.md` eq. (0.32) gives the correction factor $\sqrt{(N - n)/(N - 1)}$,
#' which is 0.975 for $N = 2{,}000$ and 1.000 for $N = 2{,}000{,}000$. With 600
#' repeats that 2.5% difference is lost in the simulation noise.

#+ fig_fraction_sampled
course$show_plot("fraction_sampled", function() {
  bins <- seq(TRUE_MEAN - 1.5, TRUE_MEAN + 1.5, length.out = 40)
  graphics::hist(means_small, breaks = bins, col = grDevices::adjustcolor("#e08214", 0.6),
                 border = "white", main = "Same n, same spread, whatever the population size",
                 xlab = "mean of a sample of 100", ylab = "repeats", ylim = c(0, 80))
  graphics::hist(means_big, breaks = bins, col = grDevices::adjustcolor("#2166ac", 0.6),
                 border = "white", add = TRUE)
  graphics::legend("topright", bty = "n", fill = c("#e08214", "#2166ac"), cex = 0.8,
                   legend = c("sampling 5% of 2,000", "sampling 0.005% of 2,000,000"))
}, width = 6.5, height = 3.6)

#' **What you see.** The two histograms overlap almost perfectly. Precision
#' depends on how many independent units you measure, not on what share of the
#' population they are. This is why a poll of 1,000 people works about as well
#' in a small country as in a huge one.
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.32")

#' ## 10. Looking back: we kept repeating ourselves
#'
#' Count how often this notebook did the same three things: pick a random
#' sample, compute its mean, store the result. Section 6 did it once, Section 7
#' did it in two loops, Section 9 did it again. Each time we retyped the lines
#' and changed a number or two. That is how mistakes creep in.
#'
#' The fix is to write those lines once, give them a name, and call the name
#' whenever we need them. That is a **function**, and it is where
#' [F2](F2_probability_basics.nb.html) starts.
#'
#' # Problems
#'
#' Each problem starts with a figure or table that sets it up. Replace every
#' `.___` and run the chunk. If a blank is left, the chunk prints a reminder
#' instead of an error. The solution is below each problem, commented out; to
#' use it, delete the `# ` at the start of each line.
#'
#' ## Problem 1: Does a bigger sample fix a biased one?
#'
#' Suppose your mice are not chosen at random. Without meaning to, you always
#' pick from the heaviest 60%, because the big mice are the easiest to catch.
#' The figure shows which part of the population you are sampling from.
#'
#' `stats::quantile(population, 0.40)` is the weight below which 40% of the
#' population lies (the 0.40 [quantile](../../../glossary.md#quantile)).
#' `population[population > cut]` keeps only the values above it: the
#' condition `population > cut` gives one TRUE or FALSE per mouse, and the
#' square brackets keep the TRUE ones.

#+ fig_biased_frame
cut <- stats::quantile(population, 0.40)
light_mice <- population[population <= cut]
heavy_mice <- population[population > cut]

course$show_plot("biased_frame", function() {
  bins <- seq(floor(min(population)), ceiling(max(population)), by = 0.25)
  graphics::hist(heavy_mice, breaks = bins, col = "#e08214", border = "white",
                 main = "A biased sampling frame", xlab = "weight (g)",
                 ylab = "number of mice")
  graphics::hist(light_mice, breaks = bins, col = "#bdbdbd", border = "white", add = TRUE)
  graphics::abline(v = mu, col = "#b2182b", lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8,
                   fill = c("#bdbdbd", "#e08214", NA), border = c("black", "black", NA),
                   lwd = c(NA, NA, 2), col = c(NA, NA, "#b2182b"),
                   legend = c("never sampled", "the heaviest 60%: what you sample",
                              sprintf("mu = %.2f", mu)))
})

#' **Your task.** Complete the loop so that, for each $n$, it computes the
#' mean of a *random* sample of the whole population and of a sample taken
#' only from the heaviest 60%.
#'
#' **Hint.** A random sample of size `n` from a vector `x` is `sample(x, n)`.
#'
#' **What you should see.** Both columns settle down as $n$ grows, but the
#' biased column settles on the wrong number, about 1.3 g too heavy.

#+ problem1
exercise({
  sizes <- c(10, 100, 1000, 10000)
  fair_mean <- numeric(4)
  biased_mean <- numeric(4)
  for (i in 1:4) {
    fair_mean[i] <- mean(sample(population, sizes[i]))
    biased_mean[i] <- mean(sample(.___, sizes[i]))
  }
  course$show_table(data.frame(n = sizes, random_sample = fair_mean,
                               heaviest_60_sample = biased_mean))
  cat(sprintf("truth mu = %.3f\n", mu))
})
## SOLUTION (uncomment to check)
# sizes <- c(10, 100, 1000, 10000)
# fair_mean <- numeric(4)
# biased_mean <- numeric(4)
# for (i in 1:4) {
#   fair_mean[i] <- mean(sample(population, sizes[i]))
#   biased_mean[i] <- mean(sample(heavy_mice, sizes[i]))
# }
# course$show_table(data.frame(n = sizes, random_sample = fair_mean,
#                              heaviest_60_sample = biased_mean))
# cat(sprintf("truth mu = %.3f\n", mu))

#' **Explanation.** The random column closes in on $\mu$. The biased column
#' closes in just as tightly, on the wrong number. More data makes a biased
#' estimate *more precisely wrong*, which gives you more confidence in a false
#' answer. Sample size fixes **noise**; it does nothing about **bias**. How
#' you choose units matters more than how many you choose. That is why
#' [randomisation](../../../glossary.md#randomisation) is the most valuable
#' single step in an experiment (Topic 1).
#'
#' ## Problem 2: The median and a typo
#'
#' Here are 20 weights from the population as a dot plot. Now suppose one of
#' them was typed as 240 instead of 24.0, a misplaced decimal point.
#'
#' The **[median](../../../glossary.md#median)** is the middle value after
#' sorting (for an even count, the average of the two middle values). Unlike
#' the mean, it uses only the *order* of the values.

#+ fig_clean_sample
clean <- sample(population, 20)

course$show_plot("clean_sample", function() {
  graphics::plot(clean, rep(0, 20), pch = 19, col = "#2166ac", yaxt = "n",
                 ylab = "", xlab = "weight (g)", main = "20 clean weights")
  graphics::abline(v = mean(clean), col = "#b2182b", lwd = 2)
  graphics::abline(v = stats::median(clean), col = "#e08214", lwd = 2, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, lty = c(1, 2),
                   col = c("#b2182b", "#e08214"),
                   legend = c(sprintf("mean %.2f", mean(clean)),
                              sprintf("median %.2f", stats::median(clean))))
}, width = 7.5, height = 2.2)

#' **Your task.** Add the typo (240) to the sample, then compute the mean,
#' median and SD of both versions.
#'
#' **Hints.** `c(x, 240)` returns `x` with 240 added at the end. The median is
#' `stats::median(x)`. The sample SD is `stats::sd(x)`.
#'
#' **What you should see.** The mean jumps by about 10 g, the SD by much more,
#' and the median hardly moves.

#+ problem2
exercise({
  dirty <- c(clean, .___)
  course$show_table(data.frame(
    data = c("clean (n = 20)", "with the typo (n = 21)"),
    mean = c(mean(clean), mean(dirty)),
    median = c(stats::median(clean), .___),
    SD = c(stats::sd(clean), stats::sd(dirty))
  ), digits = 2)
})
## SOLUTION (uncomment to check)
# dirty <- c(clean, 240)
# course$show_table(data.frame(
#   data = c("clean (n = 20)", "with the typo (n = 21)"),
#   mean = c(mean(clean), mean(dirty)),
#   median = c(stats::median(clean), stats::median(dirty)),
#   SD = c(stats::sd(clean), stats::sd(dirty))
# ), digits = 2)

#' **Explanation.** One wrong value moves the mean by roughly
#' $(240 - 24)/21 \approx 10$ g, because the mean adds up every value. The
#' median moves by at most half the gap between two neighbouring values: it is
#' **robust** to the typo. The SD moves most of all, because it *squares*
#' distances from the mean, so a single
#' [outlier](../../../glossary.md#outlier) inflates the spread even more than
#' the mean.
#'
#' This is why you always plot data before analysing it (Topic 3). The median
#' is not "better" than the mean; it answers a different question (a typical
#' value rather than an average).
#'
#' ## Problem 3: What is the unit?
#'
#' For each study below, decide what one row of the analysis table should be,
#' and so what $n$ is. The big numbers are tempting.

#+ designs
designs <- data.frame(
  study = c("A: 6 mice per group, one blood sample each",
            "B: 6 mice per group, 20 cells imaged per mouse",
            "C: 3 flasks per condition, each split into 3 wells",
            "D: 200 patients, one biopsy each, 20,000 genes measured",
            "E: 4 patients, 5,000 single cells sequenced per patient"),
  rows_in_raw_data = c(6, 120, 9, 200 * 20000, 20000)
)
course$show_table(designs)

#' **Your task.** Fill in $n$, the number of *independent units*: per group or
#' condition for A to C, in total for D and E.
#'
#' **Hint.** The unit is what was randomised, or what varies independently.
#' Everything measured inside one unit is a sub-sample of it, like the cells
#' in the SuperPlot.
#'
#' **What you should see.** `Correct` printed. If not, the message shows your
#' answer next to the expected one.

#+ problem3
exercise({
  n_units <- c(.___, .___, .___, .___, .___)      # studies A, B, C, D, E
  course$check(n_units, c(6, 6, 3, 200, 4), what = "n for A-E")
})
## SOLUTION (uncomment to check)
# n_units <- c(6, 6, 3, 200, 4)
# course$check(n_units, c(6, 6, 3, 200, 4), what = "n for A-E")

#' **Explanation.**
#'
#' - **A:** 6 mice, one value each: $n = 6$.
#' - **B:** 120 cells, but cells share a mouse; average them to 6 mouse
#'   values: $n = 6$. This is the SuperPlot of Section 8.
#' - **C:** the wells are technical replicates of their flask: $n = 3$.
#' - **D:** the 20,000 genes are *variables*, not units: $n = 200$. There are
#'   also 20,000 tests, which is the
#'   [multiple testing](../../../glossary.md#multiple-testing) problem (Topic 8).
#' - **E:** 20,000 cells from 4 people: $n = 4$. This is the single-cell
#'   version of pseudoreplication (Topic 21).
#'
#' In D and E the big number is not $n$, and the two lead to different
#' problems with opposite fixes.
#'
#' ## What to take away
#'
#' 1. A **unit** is the thing that varies independently. Counting sub-samples
#'    as units (pseudoreplication) is one of the most common errors in
#'    biology; a SuperPlot shows it at a glance.
#' 2. **Greek letters are the truth** ($\mu$, $\sigma$); Latin letters are
#'    your estimates ($\bar y$, $s$).
#' 3. A sample mean is **unbiased but noisy**: every experiment gives a
#'    different answer, and the spread of those answers is the **standard
#'    error**, $\sigma/\sqrt{n}$.
#' 4. A larger $n$ reduces **noise**. It does nothing about **bias**.
#' 5. What matters is the **size** of the sample, not the fraction of the
#'    population it covers.
#' 6. In R: a value has a name and a type; vectors hold many values; tables
#'    hold one row per unit; a loop repeats steps; functions from packages are
#'    written `package::function`. And when you repeat the same steps, it is
#'    time for a function of your own.
#'
#' **Next:** [F2 Probability basics](F2_probability_basics.nb.html) writes our
#' first functions and uses them to turn "how often" into numbers you can
#' calculate with.
