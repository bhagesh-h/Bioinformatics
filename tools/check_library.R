# Check the R course library (statsR/biostat/*.R) without running any module.
#
# Every library file is loaded the way notebooks load it, with
# course$library(name), into an environment whose parent is base R. For each
# function, codetools::findGlobals lists the names it uses but does not define;
# each must be found from that environment (base R, the file itself, or a
# library file it says it needs). A name that is not found means the function
# relies on something only a notebook defines, or calls a stats/graphics
# function without its package:: prefix.
#
#   docker run --rm -v "$PWD":/work -w /work learn-stats-r:1.0 Rscript tools/check_library.R
course_root <- getwd()
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
files <- sort(list.files(file.path(course_root, "statsR", "biostat"), pattern = "[.]R$"))
problems <- character(0)
for (f in files) {
  name <- sub("[.]R$", "", f)
  env <- tryCatch(course$library(name), error = function(e) {
    problems <<- c(problems, sprintf("%s: does not load: %s", f, conditionMessage(e)))
    NULL
  })
  if (is.null(env)) next
  for (obj in ls(env)) {
    fun <- get(obj, envir = env)
    if (!is.function(fun)) next
    used <- codetools::findGlobals(fun, merge = TRUE)
    for (u in used) {
      if (!exists(u, envir = env, inherits = FALSE) &&
          !exists(u, envir = baseenv(), inherits = FALSE)) {
        problems <- c(problems, sprintf("%s: %s() uses '%s', which it cannot see", f, obj, u))
      }
    }
  }
}
if (length(problems)) {
  cat(problems, sep = "\n")
  quit(status = 1)
}
cat(sprintf("R library: %d files, all names resolve\n", length(files)))
