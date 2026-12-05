args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
code <- normalizePath("figures")
source(file.path(code, "revision_figure_helpers.R"), encoding = "UTF-8")
revision <- revision_context(code, args[1L])
dir.create(args[2L], recursive = TRUE, showWarnings = FALSE)
setwd(args[2L])
for (cohort in c("development", "external")) {
  for (measure in c("roc", "calibration", "dca")) {
    script <- paste0(cohort, "_", measure, ".R")
    sys.source(file.path(code, script), envir = new.env(parent = globalenv()))
  }
}
