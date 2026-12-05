source("model/revision_bootstrap_core.R", local = TRUE,
       encoding = "UTF-8")
cfg <- default_bootstrap_config()
cfg$expected_n <- 344L
cfg$expected_events <- 237L
d <- prepare_model_data(readxl::read_excel(commandArgs(TRUE)[1L]), cfg)$data
retained <- correlation_screen(d, cfg)$retained
stopifnot(all(c("alt", "crea") %in% retained), !"ast" %in% retained)
x_linear <- make_design(d, retained, cfg)$x
x_rcs <- x_linear
knots_used <- list()
for (v in c("alt", "crea")) {
  knots <- unname(quantile(d[[v]], c(.1, .5, .9)))
  stopifnot(length(unique(knots)) == 3L)
  knots_used[[v]] <- knots
  # 三节点RCS = 已有的原始线性列 + 一个非线性基函数列
  nonlinear <- Hmisc::rcspline.eval(d[[v]], knots = knots, inclx = FALSE)
  colnames(nonlinear) <- paste0(v, "_nonlinear")
  x_rcs <- cbind(x_rcs, nonlinear)
}
y <- d[[cfg$outcome]]
set.seed(123)
foldid <- make_cv_folds(y, d$.patient_id, cfg$nfolds, cfg$grouped_duplicate_folds)
fit_lasso <- function(x) {
  glmnet::cv.glmnet(x, y, family = "binomial", alpha = 1, foldid = foldid,
                    type.measure = cfg$cv_measure, standardize = cfg$standardize)
}
fits <- lapply(list(linear = x_linear, rcs = x_rcs), fit_lasso)
print(knots_used)
for (model in names(fits)) {
  for (rule in c("lambda.1se", "lambda.min")) {
    fit <- fits[[model]]
    b <- as.matrix(coef(fit, s = rule))[, 1]
    cat("\n", model, rule, "lambda =", fit[[rule]], "\n")
    print(b[intersect(c("alt", "alt_nonlinear", "crea", "crea_nonlinear"), names(b))])
    cat("Selected:", paste(names(b)[b != 0 & names(b) != "(Intercept)"], collapse = ", "), "\n")
  }
}
