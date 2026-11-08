# Small helpers that every R notebook in this course uses.
#
# A notebook finds the course folder and loads this file in its first chunk:
#
#   course_root <- getwd()
#   while (!file.exists(file.path(course_root, "stats.md")) &&
#          dirname(course_root) != course_root) {
#     course_root <- dirname(course_root)
#   }
#   source(file.path(course_root, "statsR", "course.R"))
#
# This creates one object, `course`, that holds the helpers. You call them by
# their full name, so you can always see where a function comes from:
#
#   course$setup("F1_variables_populations_samples")   make the results folder
#   course$show_plot("name", function() { ... })        draw a figure: shown under
#                                                       the chunk in a notebook,
#                                                       always saved as a PNG file
#   course$show_table(df)                               print a table, rounded
#   course$check(my_answer, 42)                         check a problem answer
#   course$show_equations("0.27", "0.28")               play equation animations
#   course$show_animation("sampling_distribution")      play a concept animation
#   course$library("plots")                             load part of the course
#                                                       library (Foundations 4)
#
# Two names are made on their own, because the problems use them bare:
#
#   .___          a blank for you to fill in (dot, three underscores)
#   exercise({})  wraps a problem: if a .___ is still there you get a short
#                 reminder instead of an error that stops the notebook
#
# Functions from R's own packages are written with the package name in front,
# stats::sd(x), graphics::hist(x), so you can always tell where they live.

if (!exists("course_root")) course_root <- root      # TRANSITION: old modules set `root`
options(scipen = 8)  # print 2000000, not 2e+06

course <- new.env()
course$root <- course_root
course$in_notebook <- isTRUE(getOption("knitr.in.progress"))
course$out <- NULL

# Make results/r/<name>/ (under $STATS_OUT instead, if that is set) and
# remember it as the place where figures are saved.
course$setup <- function(name) {
  base <- Sys.getenv("STATS_OUT", unset = file.path(course$root, "results"))
  course$out <- file.path(base, "r", name)
  dir.create(course$out, recursive = TRUE, showWarnings = FALSE)
  invisible(course$out)
}

# One look for every base-graphics figure in the course.
course$style <- function() {
  graphics::par(mar = c(4.2, 4.2, 2.6, 1), mgp = c(2.4, 0.7, 0), las = 1,
                bty = "l", cex.main = 1.0, font.main = 2, cex.lab = 0.95,
                cex.axis = 0.85)
}

# Draw a figure and save it as <name>.png in the results folder.
#   name    file name without .png
#   draw    a function with no arguments that draws the figure
#   width, height   size in inches
course$show_plot <- function(name, draw, width = 7.5, height = 4) {
  folder <- if (is.null(course$out)) file.path(course$root, "results") else course$out
  path <- file.path(folder, paste0(name, ".png"))
  # A drawing may use random numbers (jitter, a bootstrap). Remember the
  # random-number state, so the second copy below draws exactly the same
  # picture and leaves the state as a single drawing would.
  seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  grDevices::png(path, width = width, height = height, units = "in", res = 110)
  course$style()
  draw()
  invisible(grDevices::dev.off())
  if (course$in_notebook) {
    if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
    course$style()
    draw()               # knitr captures this second copy and shows it inline
  } else {
    cat(sprintf("  [figure saved: %s]\n",
                sub(paste0("^", course$root, "/?"), "", path)))
  }
  invisible(path)
}

# Print a data frame, matrix or vector with numbers rounded to `digits`.
course$show_table <- function(df, digits = 3) {
  if (is.matrix(df) || is.atomic(df)) {
    if (is.numeric(df)) df <- round(df, digits)
    print(df)
    return(invisible(df))
  }
  df <- as.data.frame(df)
  is_number <- vapply(df, is.numeric, logical(1))
  df[is_number] <- lapply(df[is_number], round, digits)
  default_names <- identical(rownames(df), as.character(seq_len(nrow(df))))
  print(df, row.names = !default_names)
  invisible(df)
}

# Play course animations under the chunk (in a notebook); in a script, print
# where the videos are.
#   course$show_animation("sampling_distribution")   a concept animation
#   course$show_animation("0.28")                    an equation's walkthrough
#   course$show_equations("0.27", "0.28")            several equations in order
# The videos are made by tools/build_animations.sh and stay in
# animations/rendered/ for reuse anywhere. The notebook links to them rather
# than copying them in. The video's address sits in an attribute of our own,
# data-course-video, and a tiny script sets the real source when the page
# opens; rmarkdown would otherwise copy every video into the self-contained
# notebook and make it several MB larger.
course$animation_file <- function(name) {
  name <- as.character(name)
  if (grepl("^[0-9]", name)) {
    file.path("animations", "rendered", "equations", paste0("eq_", gsub(".", "_", name, fixed = TRUE), ".mp4"))
  } else {
    file.path("animations", "rendered", paste0(name, ".mp4"))
  }
}

course$animation_html <- function(name, caption = NULL, width = 640) {
  name <- as.character(name)
  if (is.null(caption)) caption <- if (grepl("^[0-9]", name)) sprintf("Eq. (%s)", name) else ""
  # Notebooks live in statsR/notebooks/<track>/, three folders below the course root.
  sprintf(paste0('<figure style="margin:0.6em 0"><video data-course-video="../../../%s" width="%d" controls muted ',
                 'playsinline preload="metadata"></video><figcaption style="font-size:90%%;color:#555">%s</figcaption>',
                 '</figure><script>(function (s) { var v = s.previousElementSibling.querySelector("video"); ',
                 'v.src = v.getAttribute("data-course-video"); })(document.currentScript);</script>'),
          course$animation_file(name), width, caption)
}

course$show_equations <- function(...) {
  names <- as.character(c(...))
  files <- vapply(names, course$animation_file, character(1))
  made <- file.exists(file.path(course$root, files))
  for (f in files[!made]) cat(sprintf("  [animation not made yet: %s (run tools/build_animations.sh)]\n", f))
  if (!any(made)) return(invisible(NULL))
  if (!course$in_notebook) {
    for (f in files[made]) cat(sprintf("  [animation: %s]\n", f))
    return(invisible(files[made]))
  }
  knitr::asis_output(paste(vapply(names[made], course$animation_html, character(1)), collapse = "\n"))
}

course$show_animation <- function(name, caption = NULL, width = 640) {
  file <- course$animation_file(name)
  if (!file.exists(file.path(course$root, file)) || !course$in_notebook) return(course$show_equations(name))
  knitr::asis_output(course$animation_html(name, caption, width))
}

# Print whether `got` matches `want` (numbers within tol, else equality).
course$check <- function(got, want, tol = 1e-6, what = "your answer") {
  ok <- if (is.numeric(got) && is.numeric(want)) {
    isTRUE(all(abs(got - want) <= tol))
  } else {
    isTRUE(all.equal(got, want))
  }
  shown <- paste(format(got), collapse = ", ")
  if (ok) {
    cat(sprintf("  Correct: %s = %s\n", what, shown))
  } else {
    cat(sprintf("  Not quite: %s = %s, expected %s\n", what, shown,
                paste(format(want), collapse = ", ")))
  }
  invisible(ok)
}

# Load one file of the course library, statsR/biostat/<name>.R, and return it
# as an environment: plots <- course$library("plots"); plots$volcano(...).
# The file is read into a fresh environment whose parent is base R, so its
# functions only see base R, each other, and the library files it says it
# needs (a "# needs:" line at the top). That is why library code writes
# stats::sd() and graphics::hist() in full.
course$library <- function(name) {
  file <- file.path(course$root, "statsR", "biostat", paste0(name, ".R"))
  if (!file.exists(file)) stop("there is no library file biostat/", name, ".R")
  env <- new.env(parent = baseenv())
  needs <- grep("^# needs:", readLines(file, n = 20), value = TRUE)
  if (length(needs)) {
    for (dep in trimws(strsplit(sub("^# needs:", "", needs[1]), ",")[[1]])) {
      assign(dep, course$library(dep), envir = env)
    }
  }
  sys.source(file, envir = env)
  env
}

# ---------------------------------------------------------------------------
# Fill-in-the-blank machinery
# ---------------------------------------------------------------------------
# In R a name cannot start with "_", so the blank is written .___ (dot first).
.___ <- structure(list(), class = "course_blank")

exercise <- function(code) {
  expr <- substitute(code)
  if (".___" %in% all.names(expr)) {
    cat("  Not yet: replace every .___ in this chunk, then run it again.\n")
    return(invisible(NULL))
  }
  eval(expr, parent.frame())      # filled in: run it where the chunk lives
}

# TRANSITION: the names the not-yet-rewritten modules still use. Remove once
# every module calls course$... .
root <- course_root
IN_NOTEBOOK <- course$in_notebook
OUT <- NULL
COL <- c(blue = "#2166ac", red = "#b2182b", orange = "#e08214",
         green = "#1b7837", purple = "#762a83", grey = "#636363")
course_setup <- function(name) {
  OUT <<- course$setup(name)
  invisible(OUT)
}
show_plot <- course$show_plot
show_table <- course$show_table
check <- course$check
