# Run with Rscript from any working directory.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) stop("Usage: Rscript main.R development.xlsx external.xlsx output_directory [primary|culture_positive|exclude_polymicrobial_kp]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
code <- dirname(normalizePath(script))
core <- file.path(code, "revision_bootstrap_core.R")
engine <- new.env()
sys.source(core, envir = engine)
engine$check_dependencies()
development <- as.data.frame(readxl::read_excel(args[1L]))
external <- as.data.frame(readxl::read_excel(args[2L]))
cfg <- engine$default_bootstrap_config()
cohort <- if (length(args) == 4L) args[4L] else "primary"
counts <- switch(cohort, primary = c(344L,237L,202L,131L),
                 culture_positive = c(316L,237L,194L,131L),
                 exclude_polymicrobial_kp = c(338L,231L,196L,125L),
                 stop("Unknown cohort"))
cfg$expected_n <- counts[1L]
cfg$expected_events <- counts[2L]
dir.create(args[3L], recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(args[3L])
invisible(engine$run_revision_bootstrap(
  development = development, external = external, cfg = cfg,
  B = 1000L, B_inner = 100L, B_external = 1000L,
  seed = 2000L, original_seed = 123L, workers = 2L,
  out_dir = root, module_file = core, expected_external_n = counts[3L],
  expected_external_events = counts[4L], require_original_predictors = cohort == "primary",
  run_label = "FORMAL", stage = "all"
))
source(file.path(code, "evaluable_main.R"))
run_evaluable_main(root, core)
