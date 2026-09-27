# Helpers shared by every R module and notebook in this course.
#
# Each module starts with the same three lines:
#
#   root <- getwd()
#   while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
#   source(file.path(root, "statsR", "course.R"))
#
# The loop walks up from wherever the file is run until it finds the top folder
# of the repository (the one that holds stats.md); source() then runs this
# file, which defines the functions below.
#
# What you get
#   course_setup(name)         create results/r/<name>/ and remember it
#   show_plot(name, draw, ...) draw a figure: in a notebook it appears below the
#                              chunk; always saved to results/r/<name>/<fig>.png.
#                              `draw` is a function that makes the plot.
#   show_table(df)             print a data frame with rounded numbers
#   .___                       a blank for you to fill in (dot, three underscores)
#   exercise({ ... })          wraps a problem: if a .___ is still there you get
#                              a reminder instead of an error that stops the file
#   check(got, want)           compares your answer with the expected value
#   COL                        the course palette: blue data, red truth, grey background

IN_NOTEBOOK <- isTRUE(getOption("knitr.in.progress"))
options(scipen = 8)  # print 2000000, not 2e+06
OUT <- NULL          # set by course_setup(); `root` comes from the module's first lines

COL <- c(blue = "#2166ac", red = "#b2182b", orange = "#e08214",
         green = "#1b7837", purple = "#762a83", grey = "#636363")

course_setup <- function(name) {
  base <- Sys.getenv("STATS_OUT", unset = file.path(root, "results"))
  OUT <<- file.path(base, "r", name)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  invisible(OUT)
}

# Clean default look for base graphics, applied inside every show_plot().
.course_par <- function() {
  par(mar = c(4.2, 4.2, 2.6, 1), mgp = c(2.4, 0.7, 0), las = 1, bty = "l",
      cex.main = 1.0, font.main = 2, cex.lab = 0.95, cex.axis = 0.85)
}

show_plot <- function(name, draw, width = 7.5, height = 4) {
  path <- file.path(OUT %||% file.path(root, "results"), paste0(name, ".png"))
  png(path, width = width, height = height, units = "in", res = 110)
  .course_par(); draw(); invisible(dev.off())
  if (IN_NOTEBOOK) {
    .course_par(); draw()          # knitr captures this copy and shows it inline
  } else {
    cat(sprintf("  [figure saved: %s]\n", sub(paste0("^", root, "/?"), "", path)))
  }
  invisible(path)
}

show_table <- function(df, digits = 3) {
  if (is.matrix(df) || is.atomic(df)) {           # matrices and named vectors
    if (is.numeric(df)) df <- round(df, digits)
    print(df)
    return(invisible(df))
  }
  df <- as.data.frame(df)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], round, digits)
  default_names <- identical(rownames(df), as.character(seq_len(nrow(df))))
  print(df, row.names = !default_names)           # keep meaningful row names
  invisible(df)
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

check <- function(got, want, tol = 1e-6, what = "your answer") {
  ok <- if (is.numeric(got) && is.numeric(want)) {
    isTRUE(all(abs(got - want) <= tol))
  } else {
    isTRUE(all.equal(got, want))
  }
  if (ok) cat(sprintf("  Correct: %s = %s\n", what, paste(format(got), collapse = ", ")))
  else cat(sprintf("  Not quite: %s = %s, expected %s\n", what,
                   paste(format(got), collapse = ", "), paste(format(want), collapse = ", ")))
  invisible(ok)
}
