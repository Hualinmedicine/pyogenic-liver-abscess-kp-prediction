metric_names <- function() {
  c("AUC", "Sensitivity", "Specificity", "PPV", "NPV",
    "Calibration_intercept", "Calibration_slope", "Brier_score",
    "OE_ratio", "ICI")
}

default_bootstrap_config <- function() {
  continuous <- c("age", "bmi", "sbp", "dbp", "day", "wbc", "neu",
                  "rbc", "hb", "plt", "crp", "pct", "alt", "ast", "alb",
                  "tbil", "dbil", "bun", "crea", "fpg", "length")
  binary <- c("sex", "dm", "surgery", "gallstones", "cholecystitis",
              "disgusting", "vomiting", "flatulence", "stomach_ache",
              "fever", "quantity", "form", "density", "boundary")
  list(
    outcome = "kp",
    candidate_vars = c(continuous, binary[1:11], "location", binary[12:14]),
    continuous_vars = continuous,
    binary_vars = binary,
    # Nominal location: right = 1, left = 2, bilateral = 3.
    # Change to list() ONLY if the original procedure intentionally used
    # numeric location; that would impose an ordinal linear effect.
    factor_levels = c(setNames(rep(list(c("0", "1")), length(binary)), binary),
                      list(location = c("1", "2", "3"))),
    correlation_scope = "listed_pairs",
    correlation_threshold = 0.70,
    # First two columns define the seven pairs in Supplementary Table S8.
    correlation_pairs = data.frame(
      first = c("wbc", "rbc", "alt", "tbil", "bun", "sbp", "crp"),
      second = c("neu", "hb", "ast", "dbil", "crea", "dbp", "pct"),
      prefer = c("wbc", "hb", "alt", "dbil", "crea", "sbp", "crp"),
      stringsAsFactors = FALSE
    ),
    # Used only when correlation_scope = "all_pairs". Earlier means preferred.
    correlation_priority = c("hb", "alt", "dbil", "wbc", "crea", "sbp",
                             "crp", "day", "age", "bmi", "fpg", "alb",
                             "plt", "length", "neu", "rbc", "ast", "tbil",
                             "bun", "dbp", "pct"),
    nfolds = 10L,
    cv_measure = "mse",
    standardize = TRUE,
    grouped_duplicate_folds = TRUE,
    # Optional saved original fold assignments. Only the original fit uses
    # them; every bootstrap sample gets newly constructed folds.
    original_foldid = NULL,
    ici_df = 2L, # existing external script: logistic natural spline of LP
    prob_epsilon = 1e-8,
    min_valid_fraction = 0.95,
    additional_two_stage_metrics = character(), # e.g. c("ICI", "NPV") after methodological review
    expected_n = NULL,
    expected_events = NULL,
    expected_original_predictors = c("day", "crp", "surgery", "cholecystitis")
  )
}

check_dependencies <- function() {
  required <- c("glmnet", "pROC", "lpSolve")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install missing packages first: ", paste(missing, collapse = ", "),
         ". For example: install.packages(c('glmnet', 'pROC', 'lpSolve'))")
  }
}

numeric_strict <- function(x, label) {
  if (is.logical(x)) return(as.numeric(x))
  if (is.factor(x)) x <- as.character(x)
  out <- suppressWarnings(as.numeric(x))
  if (any(is.na(out) & !is.na(x))) stop("Non-numeric values in: ", label)
  if (any(!is.finite(out) & !is.na(out))) stop("Infinite values in: ", label)
  out
}

prepare_model_data <- function(data, cfg) {
  if (!is.data.frame(data)) stop("data must be a data.frame or tibble.")
  d <- as.data.frame(data)
  names(d) <- tolower(trimws(names(d)))
  # Explicit aliases for the supplied Excel files.
  if ("k-p" %in% names(d) && !"kp" %in% names(d)) names(d)[names(d) == "k-p"] <- "kp"
  if (anyDuplicated(names(d))) stop("Column names are duplicated after normalization.")
  need <- c(cfg$outcome, cfg$candidate_vars)
  if (anyDuplicated(need)) stop("Outcome and candidate_vars must be distinct.")
  if (any(!cfg$continuous_vars %in% cfg$candidate_vars) ||
      any(!cfg$binary_vars %in% cfg$candidate_vars)) stop("Invalid variable configuration.")
  missing <- setdiff(need, names(d))
  if (length(missing)) stop("Missing candidate columns: ", paste(missing, collapse = ", "),
                            ". Supply the full pre-screening candidate dataset.")
  d <- d[, need, drop = FALSE]
  factors <- names(cfg$factor_levels)
  for (v in setdiff(need, factors)) d[[v]] <- numeric_strict(d[[v]], v)
  for (v in factors) {
    raw <- as.character(d[[v]])
    allowed <- as.character(cfg$factor_levels[[v]])
    if (any(!is.na(raw) & !raw %in% allowed)) stop("Unknown factor levels in: ", v)
    d[[v]] <- factor(raw, levels = allowed)
  }
  if (any(!is.na(d[[cfg$outcome]]) & !d[[cfg$outcome]] %in% c(0, 1))) {
    stop("The outcome must be coded 0 = non-KP, 1 = KP.")
  }
  for (v in cfg$binary_vars) {
    if (any(!is.na(d[[v]]) & !d[[v]] %in% c(0, 1))) stop("Binary variable not coded 0/1: ", v)
  }
  if (anyNA(d)) stop("Supply the complete-case development cohort.")
  rownames(d) <- NULL
  d$.patient_id <- seq_len(nrow(d))
  events <- sum(d[[cfg$outcome]])
  if (!is.null(cfg$expected_n) && nrow(d) != cfg$expected_n) {
    stop("Complete-case N is ", nrow(d), "; expected ", cfg$expected_n, ". Verify the analysis dataset.")
  }
  if (!is.null(cfg$expected_events) && events != cfg$expected_events) {
    stop("KP events = ", events, "; expected ", cfg$expected_events,
         ". Verify the outcome coding; do not change outcomes merely to match the manuscript.")
  }
  if (length(unique(d[[cfg$outcome]])) != 2L) stop("Both outcome classes are required.")
  list(data = d)
}

phase_seed <- function(seed, phase, index = 0L) {
  as.integer((as.double(seed) + 1000003 * phase + 104729 * index) %% 2147483646 + 1)
}

capture_warnings <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = unique(warnings))
}

correlation_screen <- function(d, cfg) {
  vars <- cfg$candidate_vars
  constant <- vars[vapply(d[, vars, drop = FALSE], function(x) length(unique(x)) < 2L,
                         logical(1))]
  remaining <- setdiff(vars, constant)
  if (cfg$correlation_scope == "listed_pairs") {
    pairs <- cfg$correlation_pairs
    if (any(!unlist(pairs[, c("first", "second")]) %in% cfg$continuous_vars)) {
      stop("All correlation pairs must refer to continuous candidate variables.")
    }
    if (any(!pairs$prefer %in% cfg$continuous_vars) ||
        any(pairs$prefer != pairs$first & pairs$prefer != pairs$second)) {
      stop("Each pair preference must be one of its two variables.")
    }
  } else if (cfg$correlation_scope == "all_pairs") {
    priority <- cfg$correlation_priority
    if (!setequal(priority, cfg$continuous_vars) || anyDuplicated(priority)) {
      stop("For all_pairs, correlation_priority must list all continuous predictors once.")
    }
    pair_matrix <- utils::combn(priority, 2L)
    pairs <- data.frame(first = pair_matrix[1L, ], second = pair_matrix[2L, ],
                        prefer = pair_matrix[1L, ], stringsAsFactors = FALSE)
  } else stop("correlation_scope must be listed_pairs or all_pairs.")
  pairs$rho <- NA_real_
  pairs$excluded <- ""
  for (i in seq_len(nrow(pairs))) {
    a <- pairs$first[i]; b <- pairs$second[i]
    if (!a %in% constant && !b %in% constant) {
      pairs$rho[i] <- stats::cor(d[[a]], d[[b]], method = "spearman")
    }
    if (is.finite(pairs$rho[i]) && abs(pairs$rho[i]) >= cfg$correlation_threshold &&
        all(c(a, b) %in% remaining)) {
      discard <- setdiff(c(a, b), pairs$prefer[i])
      remaining <- setdiff(remaining, discard)
      pairs$excluded[i] <- discard
    }
  }
  list(retained = remaining, removed = setdiff(vars, c(remaining, constant)),
       constant = constant, audit = pairs)
}

make_design <- function(d, variables, cfg) {
  if (!length(variables)) {
    return(list(x = matrix(numeric(), nrow = nrow(d), ncol = 0L), source = character()))
  }
  f <- stats::reformulate(variables)
  factor_vars <- intersect(variables, names(cfg$factor_levels))
  contrasts_arg <- if (length(factor_vars)) {
    setNames(lapply(factor_vars, function(v) stats::contr.treatment(cfg$factor_levels[[v]], base = 1L)),
             factor_vars)
  } else NULL
  mm <- stats::model.matrix(f, data = d, contrasts.arg = contrasts_arg)
  assignment <- attr(mm, "assign")
  keep <- assignment != 0L
  source_vars <- variables[assignment[keep]]
  x <- mm[, keep, drop = FALSE]
  list(x = x, source = stats::setNames(source_vars, colnames(x)))
}

make_cv_folds <- function(y, patient_id, k, grouped = TRUE) {
  id <- if (grouped) patient_id else seq_along(y)
  first <- !duplicated(id)
  groups <- id[first]; group_y <- y[first]
  if (any(vapply(split(y, id), function(v) length(unique(v)) != 1L, logical(1)))) {
    stop("A patient ID has inconsistent outcomes.")
  }
  group_fold <- integer(length(groups))
  for (level in c(0, 1)) {
    positions <- which(group_y == level)
    if (length(positions) < k) stop("Fewer than ", k, " distinct patients in an outcome class for CV.")
    group_fold[positions] <- sample(rep(seq_len(k), length.out = length(positions)))
  }
  group_fold[match(id, groups)]
}

has_separation <- function(x, y) {
  if (length(unique(y)) < 2L) return(TRUE)
  if (ncol(x) == 1L && length(unique(x[, 1L])) == 1L) return(FALSE)
  if (ncol(x) == 2L && length(unique(x[, 1L])) == 1L) {
    a <- range(x[y == 1L, 2L]); b <- range(x[y == 0L, 2L])
    if (length(unique(x[, 2L])) == 1L) return(FALSE)
    return(a[1L] >= b[2L] || a[2L] <= b[1L])
  }
  # A nonzero direction with all signed margins >= 0 and at least one > 0
  # implies complete or quasi-complete separation. Split coefficients into
  # nonnegative +/- parts, bound their sum by 1, and maximize summed margins.
  scaled <- x
  for (j in seq_len(ncol(x))) {
    sd_j <- stats::sd(x[, j])
    if (is.finite(sd_j) && sd_j > 0) scaled[, j] <- (x[, j] - mean(x[, j])) / sd_j
  }
  z <- scaled * (2 * y - 1)
  p <- ncol(z)
  answer <- lpSolve::lp(
    direction = "max", objective.in = c(colSums(z), -colSums(z)),
    const.mat = rbind(cbind(z, -z), cbind(diag(p), diag(p))),
    const.dir = c(rep(">=", nrow(z)), rep("<=", p)),
    const.rhs = c(rep(0, nrow(z)), rep(1, p))
  )
  if (answer$status != 0L) stop("Separation diagnostic LP could not be solved.")
  answer$objval > 1e-7
}

fit_glm_checked <- function(x, y, offset = NULL) {
  if (has_separation(x, y)) stop("Complete or quasi-complete separation: no finite unpenalized MLE.")
  caught <- capture_warnings(stats::glm.fit(
    x = x, y = y, offset = offset, family = stats::binomial(),
    control = stats::glm.control(maxit = 100L), singular.ok = FALSE
  ))
  fit <- caught$value
  if (!isTRUE(fit$converged) || any(!is.finite(fit$coefficients))) {
    stop("Unpenalized logistic regression failed to converge or has non-finite coefficients.")
  }
  if (any(grepl("did not converge|numerically 0 or 1|algorithm stopped", caught$warnings))) {
    stop("Unstable logistic fit / possible separation: ", paste(caught$warnings, collapse = "; "))
  }
  names(fit$coefficients) <- colnames(x)
  list(fit = fit, warnings = caught$warnings)
}

predict_pipeline <- function(model, newdata, cfg) {
  if (!length(model$selected_columns)) return(rep(stats::plogis(model$coefficients[1L]), nrow(newdata)))
  design <- make_design(newdata, model$selected_variables, cfg)$x
  missing <- setdiff(model$selected_columns, colnames(design))
  if (length(missing)) stop("Prediction design lacks: ", paste(missing, collapse = ", "))
  stats::plogis(as.vector(cbind(1, design[, model$selected_columns, drop = FALSE]) %*% model$coefficients))
}

choose_youden_cutoff <- function(y, p) {
  roc <- pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
  best <- pROC::coords(roc, x = "best", best.method = "youden",
                       ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
  thresholds <- as.numeric(best$threshold)
  # Original script selected the first pROC optimum; pROC orders thresholds
  # increasingly. Use min() to preserve that tie rule (higher sensitivity).
  # +/-Inf are valid: classify nobody / everybody positive. Do not force a
  # finite threshold or manufacture an undefined PPV/NPV for a null model.
  if (!length(thresholds) || anyNA(thresholds)) stop("Youden cutoff could not be determined.")
  min(thresholds)
}

fit_pipeline <- function(d, cfg, foldid = NULL) {
  y <- d[[cfg$outcome]]
  if (length(unique(y)) != 2L) stop("Bootstrap sample contains only one outcome class.")
  screen <- correlation_screen(d, cfg)
  design <- make_design(d, screen$retained, cfg)
  x <- design$x
  if (ncol(x)) {
    variable_columns <- apply(x, 2L, function(v) length(unique(v)) >= 2L)
    x <- x[, variable_columns, drop = FALSE]
  }
  selected <- character(); lambda <- NA_real_; cv_warnings <- character()
  if (ncol(x) >= 1L) {
    if (is.null(foldid)) {
      foldid <- make_cv_folds(y, d$.patient_id, cfg$nfolds, cfg$grouped_duplicate_folds)
    } else {
      if (length(foldid) != nrow(d) || anyNA(foldid) ||
          !setequal(unique(foldid), seq_len(cfg$nfolds))) stop("Invalid original_foldid.")
    }
    # glmnet requires at least two design columns. The artificial constant
    # column below is used only for the rare one-column case and is unselected.
    x_cv <- if (ncol(x) == 1L) cbind(x, .constant_padding = 0) else x
    cv_result <- capture_warnings(glmnet::cv.glmnet(
      x = x_cv, y = y, family = "binomial", alpha = 1,
      foldid = foldid, nfolds = cfg$nfolds, type.measure = cfg$cv_measure,
      standardize = cfg$standardize, intercept = TRUE,
      grouped = TRUE, parallel = FALSE
    ))
    cv_fit <- cv_result$value
    cv_warnings <- cv_result$warnings
    lambda <- as.numeric(cv_fit$lambda.1se)
    if (!is.finite(lambda)) stop("Non-finite lambda.1se.")
    co <- as.matrix(stats::coef(cv_fit, s = "lambda.1se"))[, 1L]
    selected <- intersect(names(co)[co != 0], colnames(x))
  }
  x_refit <- cbind("(Intercept)" = 1, x[, selected, drop = FALSE])
  refit <- fit_glm_checked(x_refit, y)
  model <- list(
    coefficients = refit$fit$coefficients, selected_columns = selected,
    selected_variables = unique(unname(design$source[selected])),
    retained_vars = screen$retained, lambda_1se = lambda,
    correlation_audit = screen$audit, correlation_removed = screen$removed,
    constant_removed = screen$constant,
    warnings = unique(c(cv_warnings, refit$warnings)),
    intercept_only = !length(selected)
  )
  model$pred_training <- predict_pipeline(model, d, cfg)
  model$cutoff <- choose_youden_cutoff(y, model$pred_training)
  model
}

get_metrics <- function(y, pred_prob, cutoff, cfg, wanted = metric_names()) {
  nm <- metric_names()
  out <- stats::setNames(rep(NA_real_, length(nm)), nm)
  issues <- character()
  y <- as.numeric(y); p <- as.numeric(pred_prob)
  if (length(y) != length(p) || any(!is.finite(p)) || any(!y %in% c(0, 1)) ||
      any(p < 0 | p > 1) || !length(y)) stop("Invalid outcomes or predictions.")
  if (length(cutoff) != 1L || is.na(cutoff)) stop("Invalid cutoff.")
  two_classes <- length(unique(y)) == 2L
  if (two_classes && "AUC" %in% wanted) {
    out["AUC"] <- as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1),
                                                direction = "<", quiet = TRUE)))
  } else if (!two_classes) issues <- c(issues, "AUC/calibration: one outcome class")
  predicted_positive <- p >= cutoff
  tp <- sum(predicted_positive & y == 1); tn <- sum(!predicted_positive & y == 0)
  fp <- sum(predicted_positive & y == 0); fn <- sum(!predicted_positive & y == 1)
  ratio <- function(num, den) if (den > 0) num / den else NA_real_
  out["Sensitivity"] <- ratio(tp, tp + fn)
  out["Specificity"] <- ratio(tn, tn + fp)
  out["PPV"] <- ratio(tp, tp + fp)
  out["NPV"] <- ratio(tn, tn + fn)
  out["Brier_score"] <- mean((p - y)^2)
  out["OE_ratio"] <- ratio(sum(y), sum(p))
  lp <- stats::qlogis(pmin(pmax(p, cfg$prob_epsilon), 1 - cfg$prob_epsilon))
  if (two_classes && any(c("Calibration_intercept", "Calibration_slope") %in% wanted)) {
    # Calibration-in-the-large: slope constrained to 1 using offset(lp).
    int <- tryCatch(fit_glm_checked(matrix(1, length(y), 1L,
                                          dimnames = list(NULL, "(Intercept)")), y, offset = lp),
                    error = function(e) e)
    if (inherits(int, "error")) issues <- c(issues, paste("Calibration intercept:", conditionMessage(int)))
    else out["Calibration_intercept"] <- int$fit$coefficients[1L]
    if (stats::sd(lp) > 1e-10) {
      slope <- tryCatch(fit_glm_checked(cbind("(Intercept)" = 1, lp = lp), y),
                        error = function(e) e)
      if (inherits(slope, "error")) issues <- c(issues, paste("Calibration slope:", conditionMessage(slope)))
      else out["Calibration_slope"] <- slope$fit$coefficients[2L]
    } else issues <- c(issues, "Calibration slope undefined: constant predictions")
  }
  # ICI uses the original external script's logistic natural spline of LP.
  # Evaluate at ALL patients, not only a plotting grid or the central 95%.
  if ("ICI" %in% wanted) {
  if (length(unique(p)) == 1L) {
    out["ICI"] <- abs(mean(y) - p[1L])
  } else if (length(unique(p)) >= 2L) {
    ici <- tryCatch(capture_warnings({
      # A one-binary-predictor model has only two probabilities: a one-df
      # calibration is saturated on that support. Do not manufacture knots.
      basis <- splines::ns(lp, df = min(cfg$ici_df, length(unique(p)) - 1L))
      xx <- cbind("(Intercept)" = 1, basis)
      smooth <- fit_glm_checked(xx, y)
      calibrated <- stats::plogis(drop(xx %*% smooth$fit$coefficients))
      if (any(!is.finite(calibrated))) stop("Spline calibration produced non-finite predictions.")
      mean(abs(calibrated - p))
    }), error = function(e) e)
    if (inherits(ici, "error")) issues <- c(issues, paste("ICI:", conditionMessage(ici)))
    else {
      out["ICI"] <- ici$value
      if (length(ici$warnings)) issues <- c(issues, paste("ICI warnings:", paste(ici$warnings, collapse = "; ")))
    }
  } else issues <- c(issues, "ICI unavailable: too few distinct predictions for spline calibration")
  }
  out <- out[wanted]
  unavailable <- names(out)[!is.finite(out)]
  if (length(unavailable)) issues <- c(issues, paste("Undefined metrics:", paste(unavailable, collapse = ", ")))
  attr(out, "issues") <- unique(issues)
  out
}

to_correction_scale <- function(x) {
  # O/E is a positive ratio. Correct on log scale, then exponentiate.
  if (is.matrix(x)) {
    z <- x[, "OE_ratio"]
    x[, "OE_ratio"] <- ifelse(is.finite(z) & z > 0, log(pmax(z, .Machine$double.xmin)), NA_real_)
  } else {
    z <- x["OE_ratio"]
    x["OE_ratio"] <- if (is.finite(z) && z > 0) log(z) else NA_real_
  }
  x
}

from_correction_scale <- function(x) {
  if (is.matrix(x)) x[, "OE_ratio"] <- exp(x[, "OE_ratio"])
  else x["OE_ratio"] <- exp(x["OE_ratio"])
  x
}

revision_seed <- function(seed, phase, b = 0L, k = 0L) {
  as.integer((as.double(seed) + 1000003 * phase + 104729 * b + 7919 * k) %% 2147483646 + 1)
}

revision_save <- function(object, file) {
  tmp <- paste0(file, ".tmp")
  saveRDS(object, tmp, version = 3)
  # Copy only after saveRDS has closed the complete temporary file.
  if (!file.copy(tmp, file, overwrite = TRUE)) stop("Cannot save checkpoint: ", file)
  unlink(tmp)
}

revision_csv <- function(x, file) {
  utils::write.csv(x, file, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

revision_empty <- function(wanted = metric_names()) setNames(rep(NA_real_, length(wanted)), wanted)

revision_pair <- function(model, training, testing, cfg, wanted = metric_names()) {
  a <- get_metrics(training[[cfg$outcome]], predict_pipeline(model, training, cfg), model$cutoff, cfg, wanted)
  t <- get_metrics(testing[[cfg$outcome]], predict_pipeline(model, testing, cfg), model$cutoff, cfg, wanted)
  list(training = a, testing = t, issues = paste(unique(c(attr(a, "issues"), attr(t, "issues"))), collapse = "; "))
}

revision_outer <- function(b, d, cfg, seed, cache_dir) {
  path <- file.path(cache_dir, sprintf("development_%04d.rds", b))
  if (file.exists(path)) return(readRDS(path))
  set.seed(revision_seed(seed, 1L, b))
  index <- sample.int(nrow(d), nrow(d), replace = TRUE)
  db <- d[index, , drop = FALSE]
  res <- tryCatch({
    set.seed(revision_seed(seed, 2L, b))
    model <- fit_pipeline(db, cfg)
    pair <- revision_pair(model, db, d, cfg)
    list(index = index, model = model, training = pair$training, testing = pair$testing,
         status = "ok", error = "", issues = paste(c(model$warnings, pair$issues), collapse = "; "))
  }, error = function(e) list(index = index, model = NULL, training = revision_empty(),
             testing = revision_empty(), status = "failed", error = conditionMessage(e), issues = ""))
  revision_save(res, path)
  res
}

revision_nested <- function(b, d, cfg, seed, K, wanted, cache_dir) {
  path <- file.path(cache_dir, sprintf("nested_%04d_K%d.rds", b, K))
  if (file.exists(path)) return(readRDS(path))
  outer <- revision_outer(b, d, cfg, seed, cache_dir)
  delta <- matrix(NA_real_, K, length(wanted), dimnames = list(NULL, wanted))
  audit <- data.frame(iteration = seq_len(K), status = "not_run", message = "")
  corrected <- revision_empty(wanted)
  if (!is.null(outer$model)) {
    db <- d[outer$index, , drop = FALSE]
    for (k in seq_len(K)) {
      one <- tryCatch({
        set.seed(revision_seed(seed, 3L, b, k))
        ii <- sample.int(nrow(db), nrow(db), replace = TRUE)
        dk <- db[ii, , drop = FALSE]
        set.seed(revision_seed(seed, 4L, b, k))
        fit <- fit_pipeline(dk, cfg)
        # Inner test population is THIS outer sample, not root d or external V.
        pair <- revision_pair(fit, dk, db, cfg, wanted)
        list(delta = to_correction_scale(pair$training) - to_correction_scale(pair$testing),
             message = paste(c(fit$warnings, pair$issues), collapse = "; "))
      }, error = function(e) e)
      if (inherits(one, "error")) {
        audit$status[k] <- "failed"; audit$message[k] <- conditionMessage(one)
      } else {
        delta[k, ] <- one$delta
        audit$status[k] <- "ok"; audit$message[k] <- one$message
      }
    }
    apparent <- to_correction_scale(outer$training)[wanted]
    for (m in wanted) {
      ok <- is.finite(delta[, m])
      if (sum(ok) >= ceiling(cfg$min_valid_fraction * K)) corrected[m] <- apparent[m] - mean(delta[ok, m])
    }
  }
  ans <- list(corrected_on_scale = corrected, valid_inner = colSums(is.finite(delta)),
              inner_delta = delta, audit = audit)
  revision_save(ans, path)
  ans
}

revision_external_data <- function(data, model, cfg, expected_n, expected_events) {
  d <- as.data.frame(data)
  names(d) <- tolower(trimws(names(d)))
  if ("k-p" %in% names(d) && !"kp" %in% names(d)) names(d)[names(d) == "k-p"] <- "kp"
  if (anyDuplicated(names(d))) stop("Duplicate external column names.")
  need <- c(cfg$outcome, model$selected_variables)
  if (length(setdiff(need, names(d)))) stop("Missing external columns: ", paste(setdiff(need, names(d)), collapse = ", "))
  d <- d[, need, drop = FALSE]
  for (v in names(d)) {
    if (v %in% names(cfg$factor_levels)) {
      raw <- as.character(d[[v]])
      if (v %in% need && any(!is.na(raw) & !raw %in% cfg$factor_levels[[v]])) stop("Unknown external factor level: ", v)
      d[[v]] <- factor(raw, levels = cfg$factor_levels[[v]])
    } else d[[v]] <- numeric_strict(d[[v]], v)
  }
  if (anyNA(d[, need, drop = FALSE])) stop("External outcome/selected predictors contain missing data; no silent exclusions.")
  if (any(!d[[cfg$outcome]] %in% c(0, 1))) stop("External outcome must be 0/1.")
  if (!is.null(expected_n) && nrow(d) != expected_n) stop("External N mismatch: ", nrow(d))
  if (!is.null(expected_events) && sum(d[[cfg$outcome]]) != expected_events) stop("External event count mismatch: ", sum(d[[cfg$outcome]]))
  d
}

revision_conditional <- function(b, y, p, cutoff, cfg, seed, phase, cache_dir, prefix) {
  path <- file.path(cache_dir, sprintf("%s_%04d.rds", prefix, b))
  if (file.exists(path)) return(readRDS(path))
  set.seed(revision_seed(seed, phase, b))
  index <- sample.int(length(y), length(y), replace = TRUE)
  ans <- tryCatch({
    values <- get_metrics(y[index], p[index], cutoff, cfg)
    list(values = values, index = index, issues = paste(attr(values, "issues"), collapse = "; "), error = "")
  }, error = function(e) list(values = revision_empty(), index = index, issues = "", error = conditionMessage(e)))
  revision_save(ans, path)
  ans
}

revision_quantile <- function(z, min_fraction) {
  ok <- is.finite(z)
  if (sum(ok) < ceiling(length(z) * min_fraction)) return(c(NA_real_, NA_real_))
  unname(stats::quantile(z[ok], c(0.025, 0.975), type = 7))
}

revision_map <- function(ids, task, args, workers, module_file, label) {
  cl <- NULL
  if (workers > 1L) {
    cl <- tryCatch(parallel::makePSOCKcluster(workers, setup_timeout = 20, outfile = ""),
       error = function(e) { warning("Parallel startup failed; using serial: ", conditionMessage(e)); NULL })
    on.exit(if (!is.null(cl)) parallel::stopCluster(cl))
    if (!is.null(cl)) {
    ready <- tryCatch({ parallel::clusterCall(cl, function(paths, module) {
      if (.Platform$OS.type == "windows") suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
      .libPaths(paths)
      module_env <- new.env(parent = globalenv())
      sys.source(module, envir = module_env, keep.source = FALSE)
      assign(".revision_module", module_env, envir = globalenv())
      NULL
    }, .libPaths(), normalizePath(module_file, winslash = "/")); TRUE },
      error = function(e) { warning("Parallel initialization failed; using serial: ", conditionMessage(e)); FALSE })
    if (!ready) { parallel::stopCluster(cl); cl <- NULL }
    }
    if (!is.null(cl)) {
    parallel::clusterCall(cl, function(a) { assign(".revision_args", a, globalenv()); NULL }, args)
    }
  }
  if (is.null(cl)) workers <- 1L
  cat(label, "active workers:", workers, "\n")
  ans <- vector("list", length(ids))
  started <- Sys.time()
  # Small batches provide progress and preserve finished checkpoint files.
  batch_size <- max(1L, workers)
  for (first in seq.int(1L, length(ids), by = batch_size)) {
    pos <- seq.int(first, min(length(ids), first + batch_size - 1L))
    if (is.null(cl)) {
      ans[pos] <- lapply(ids[pos], function(i) do.call(get(task, mode = "function"), c(list(b = i), args)))
    } else {
      ans[pos] <- parallel::parLapply(cl, ids[pos], function(i, task_name) {
        do.call(get(task_name, envir = .revision_module), c(list(b = i), .revision_args))
      }, task)
    }
    cat(sprintf("%s: %d/%d; elapsed %.1f min\n", label, max(pos), length(ids),
                as.numeric(difftime(Sys.time(), started, units = "mins"))))
    flush.console()
  }
  attr(ans, "active_workers") <- workers
  ans
}

run_revision_bootstrap <- function(development, external, cfg = default_bootstrap_config(),
                                  B = 1000L, B_inner = 100L, B_external = 1000L,
                                  seed = 2000L, original_seed = 123L, workers = 1L,
                                  out_dir, module_file, expected_external_n = 202L,
                                  expected_external_events = 131L,
                                  require_original_predictors = TRUE, run_label = "FORMAL",
                                  stage = "all") {
  check_dependencies()
  if (!stage %in% c("all", "main", "nested")) stop("stage must be all, main or nested.")
  for (n in c(B, B_inner, B_external, workers)) if (!is.finite(n) || n < 1 || n != as.integer(n)) stop("Counts must be positive integers.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cache_dir <- file.path(out_dir, "checkpoint")
  dir.create(cache_dir, showWarnings = FALSE)
  prepared <- prepare_model_data(development, cfg)
  d <- prepared$data
  identity_names <- c("Calibration_intercept", "Calibration_slope", "OE_ratio")
  nested_names <- unique(c(identity_names, cfg$additional_two_stage_metrics))
  if (any(!nested_names %in% metric_names())) stop("Unknown additional two-stage metric.")
  set.seed(original_seed)
  original <- fit_pipeline(d, cfg, foldid = cfg$original_foldid)
  original_match <- setequal(original$selected_variables, cfg$expected_original_predictors)
  if (require_original_predictors && !original_match) stop("Original LASSO selection differs from the paper: ",
       paste(original$selected_variables, collapse = ", "), ". Verify settings/data; do not force four predictors inside bootstrap.")
  v <- revision_external_data(external, original, cfg, expected_external_n, expected_external_events)
  p0 <- predict_pipeline(original, d, cfg)
  pv <- predict_pipeline(original, v, cfg)
  apparent <- get_metrics(d[[cfg$outcome]], p0, original$cutoff, cfg)
  external_point <- get_metrics(v[[cfg$outcome]], pv, original$cutoff, cfg)
  signature <- list(development = d, external = v, cfg = cfg, seed = seed,
                    original_seed = original_seed, core_md5 = unname(tools::md5sum(module_file)),
                    versions = sapply(c("glmnet", "pROC", "lpSolve"), function(x) as.character(utils::packageVersion(x))),
                    R = R.version.string, RNG = RNGkind(), nested_names = nested_names)
  signature_file <- file.path(cache_dir, "signature.rds")
  if (file.exists(signature_file)) {
    if (!identical(readRDS(signature_file), signature)) stop("Checkpoint data/settings/code differ. Use a NEW output directory.")
  } else revision_save(signature, signature_file)
  revision_csv(data.frame(Term = names(original$coefficients), Coefficient = unname(original$coefficients)),
               file.path(out_dir, "original_model_coefficients.csv"))
  revision_csv(original$correlation_audit, file.path(out_dir, "original_correlation_screening.csv"))
  revision_csv(data.frame(selected = paste(original$selected_variables, collapse = ";"),
               lambda_1se = original$lambda_1se, cutoff = original$cutoff, matches_paper_predictors = original_match),
               file.path(out_dir, "original_model_audit.csv"))
  revision_save(original, file.path(out_dir, "fixed_original_model.rds"))
  revision_csv(data.frame(row_index = seq_len(nrow(d)), kp = d[[cfg$outcome]], pred_prob = p0,
               lp = qlogis(p0), pred_class = as.integer(p0 >= original$cutoff)), file.path(out_dir, "development_predictions.csv"))
  revision_csv(data.frame(row_index = seq_len(nrow(v)), kp = v[[cfg$outcome]], pred_prob = pv,
               lp = qlogis(pv), pred_class = as.integer(pv >= original$cutoff)), file.path(out_dir, "external_predictions.csv"))
  revision_csv(rbind(data.frame(Cohort = "Development", N = nrow(d), KP = sum(d[[cfg$outcome]])),
                    data.frame(Cohort = "External", N = nrow(v), KP = sum(v[[cfg$outcome]]))), file.path(out_dir, "cohort_audit.csv"))
  common <- list(d = d, cfg = cfg, seed = seed, cache_dir = cache_dir)
  outer <- revision_map(seq_len(B), "revision_outer", common, workers, module_file, "Development")
  active_workers <- attr(outer, "active_workers")
  train <- do.call(rbind, lapply(outer, `[[`, "training"))
  test <- do.call(rbind, lapply(outer, `[[`, "testing"))
  delta <- to_correction_scale(train) - to_correction_scale(test)
  bias <- vapply(seq_len(ncol(delta)), function(j) {
    good <- is.finite(delta[, j]); if (sum(good) < ceiling(B * cfg$min_valid_fraction)) NA_real_ else mean(delta[good, j])
  }, numeric(1))
  names(bias) <- colnames(delta)
  corrected_scale <- to_correction_scale(apparent) - bias
  corrected <- from_correction_scale(corrected_scale)
  # Reuse developer bootstrap row indices for a separately labelled,
  # fixed-model conditional apparent CI. No additional model fitting.
  conditional <- t(vapply(outer, function(one) {
    ii <- one$index
    get_metrics(d[[cfg$outcome]][ii], p0[ii], original$cutoff, cfg)
  }, numeric(length(metric_names()))))
  colnames(conditional) <- metric_names()
  ext <- revision_map(seq_len(B_external), "revision_conditional",
         list(y = v[[cfg$outcome]], p = pv, cutoff = original$cutoff, cfg = cfg, seed = seed,
              phase = 5L, cache_dir = cache_dir, prefix = "external"), active_workers, module_file, "External fixed model")
  ext_values <- do.call(rbind, lapply(ext, `[[`, "values"))
  nested <- NULL
  if (stage != "main") nested <- revision_map(seq_len(B), "revision_nested",
       c(common, list(K = B_inner, wanted = nested_names)), active_workers, module_file, "Nested correction")
  nested_values <- if (is.null(nested)) matrix(NA_real_, B, length(nested_names), dimnames = list(NULL, nested_names)) else
    do.call(rbind, lapply(nested, `[[`, "corrected_on_scale"))
  result <- do.call(rbind, lapply(metric_names(), function(m) {
    app_ci <- revision_quantile(train[, m], cfg$min_valid_fraction)
    conditional_ci <- revision_quantile(conditional[, m], cfg$min_valid_fraction)
    ext_ci <- revision_quantile(ext_values[, m], cfg$min_valid_fraction)
    if (m %in% identity_names) app_ci[] <- NA_real_
    if (m %in% nested_names) {
      # Training intercept/slope/OE are fitting identities, not CI evidence.
      corr_ci <- revision_quantile(nested_values[, m], cfg$min_valid_fraction)
      if (m == "OE_ratio") corr_ci <- exp(corr_ci)
      method <- if (is.null(nested)) "PENDING_two_stage" else "two_stage_percentile"
      valid_ci <- sum(is.finite(nested_values[, m]))
    } else {
      corr_ci <- app_ci - bias[m]
      method <- "location_shifted_percentile_approximation"
      valid_ci <- sum(is.finite(train[, m]))
    }
    data.frame(Metric = m, Apparent = unname(apparent[m]), Apparent_refit_CI_lower = app_ci[1],
       Apparent_refit_CI_upper = app_ci[2], Apparent_CI_note = if (m %in% identity_names) "fitting_identity_no_refit_CI" else "refit_percentile",
       Optimism_corrected = unname(corrected[m]), Corrected_CI_lower = corr_ci[1], Corrected_CI_upper = corr_ci[2],
       Corrected_CI_method = method, Correction_scale = if (m == "OE_ratio") "log" else "identity",
       Mean_signed_bias = unname(bias[m]), Bias_MCSE = stats::sd(delta[, m], na.rm = TRUE) / sqrt(sum(is.finite(delta[, m]))),
       Valid_bias_replicates = sum(is.finite(delta[, m])), Valid_corrected_CI_replicates = valid_ci,
       Apparent_fixed_model_CI_lower = conditional_ci[1], Apparent_fixed_model_CI_upper = conditional_ci[2],
       Valid_apparent_refit = sum(is.finite(train[, m])), Valid_apparent_fixed = sum(is.finite(conditional[, m])),
       External = unname(external_point[m]), External_CI_lower = ext_ci[1], External_CI_upper = ext_ci[2],
       Valid_external = sum(is.finite(ext_values[, m])), B_development = B, B_inner = B_inner,
       B_external = B_external, Run_label = run_label, row.names = NULL)
  }))
  selected <- unlist(lapply(outer, function(x) if (is.null(x$model)) character() else x$model$selected_variables))
  frequency <- data.frame(Variable = cfg$candidate_vars,
                          Selected_count = as.integer(table(factor(selected, levels = cfg$candidate_vars))))
  frequency$Fraction_of_planned_replicates <- frequency$Selected_count / B
  revision_csv(result, file.path(out_dir, "performance_with_95CI.csv"))
  revision_csv(frequency, file.path(out_dir, "selection_frequency.csv"))
  warnings <- character()
  if (!identical(run_label, "FORMAL")) warnings <- c(warnings, "SMOKE TEST ONLY: not manuscript results.")
  if (B < 1000 || B_external < 1000) warnings <- c(warnings, "Fewer than 1000 development/external draws.")
  if (!is.null(nested) && B_inner < 100) warnings <- c(warnings, "Inner bootstrap fewer than 100.")
  if (any(vapply(outer, function(draw) draw$status != "ok", logical(1)))) warnings <- c(warnings, "Some models failed; inspect the outer inclusion summary.")
  if (any(result$Valid_bias_replicates < B) || any(result$Valid_external < B_external)) warnings <- c(warnings, "Some metrics undefined; valid-only inference can be conditional on successful fits. Inspect counts.")
  bounded <- result$Metric %in% c("AUC", "Sensitivity", "Specificity", "PPV", "NPV", "Brier_score", "ICI")
  z <- as.matrix(result[bounded, c("Optimism_corrected", "Corrected_CI_lower", "Corrected_CI_upper")])
  if (any(z < 0 | z > 1, na.rm = TRUE)) warnings <- c(warnings, "Additive correction/shifted CI outside [0,1]: preserved without clipping; review approximation.")
  if (stage == "main") warnings <- c(warnings, "Nested CI pending: rerun STAGE='all' or 'nested' in the SAME output directory.")
  answer <- list(result = result, original_model = original, cfg = cfg,
                  apparent = apparent, external_point = external_point,
                  seed = seed, original_seed = original_seed, B = B, B_inner = B_inner,
                  B_external = B_external, warnings = warnings)
  revision_save(answer, file.path(out_dir, "analysis_summary.rds"))
  cat("\nSaved:", normalizePath(out_dir, winslash = "/"), "\n")
  print(result[, c("Metric", "Apparent", "Optimism_corrected", "Corrected_CI_lower", "Corrected_CI_upper", "External")], row.names = FALSE)
  invisible(answer)
}
