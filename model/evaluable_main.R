run_evaluable_main <- function(root, core) {
  workers <- getOption("bootstrap.evaluable.workers", 4L)
  smoke <- isTRUE(getOption("bootstrap.evaluable.smoke", FALSE))
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L,
            workers == as.integer(workers))
  cluster <- if (workers > 1L) parallel::makePSOCKcluster(as.integer(workers),
                                                          setup_timeout = 30) else NULL
  if (!is.null(cluster)) on.exit(parallel::stopCluster(cluster), add = TRUE)

  refit_inner <- function(b, development, cfg, seed, outer_cache, cache, engine) {
    path <- file.path(cache, sprintf("nested_%04d_K100.rds", b))
    if (file.exists(path)) return(NULL)
    outer <- readRDS(file.path(outer_cache, sprintf("development_%04d.rds", b)))
    db <- development[outer$index, , drop = FALSE]
    wanted <- c("Calibration_intercept", "Calibration_slope", "OE_ratio")
    delta <- matrix(NA_real_, 100L, length(wanted), dimnames = list(NULL, wanted))
    audit <- data.frame(iteration = seq_len(100L), status = "", included = FALSE,
                        selected = "", selected_columns = "", message = "")
    for (k in seq_len(100L)) {
      set.seed(engine$revision_seed(seed, 3L, b, k))
      dk <- db[sample.int(nrow(db), nrow(db), replace = TRUE), , drop = FALSE]
      set.seed(engine$revision_seed(seed, 4L, b, k))
      fit <- tryCatch(engine$fit_pipeline(dk, cfg), error = identity)
      if (inherits(fit, "error")) {
        audit$status[k] <- "fit_failed"
        audit$message[k] <- conditionMessage(fit)
        next
      }
      audit$selected[k] <- paste(fit$selected_variables, collapse = "|")
      audit$selected_columns[k] <- paste(fit$selected_columns, collapse = "|")
      if (!length(fit$selected_columns)) {
        audit$status[k] <- "no_predictors"
        next
      }
      audit$status[k] <- "eligible"
      audit$included[k] <- TRUE
      pair <- tryCatch(engine$revision_pair(fit, dk, db, cfg, wanted), error = identity)
      if (inherits(pair, "error")) {
        audit$message[k] <- conditionMessage(pair)
        next
      }
      delta[k, ] <- engine$to_correction_scale(pair$training) -
        engine$to_correction_scale(pair$testing)
      audit$message[k] <- paste(c(fit$warnings, pair$issues), collapse = " | ")
    }
    tmp <- paste0(path, ".tmp")
    saveRDS(list(inner_delta = delta, audit = audit), tmp)
    if (!file.rename(tmp, path)) stop("Could not finalize ", path)
    NULL
  }
  environment(refit_inner) <- baseenv()
  ici <- function(y, p, cfg, engine) {
    lp <- qlogis(pmin(pmax(p, cfg$prob_epsilon), 1 - cfg$prob_epsilon))
    support <- sort(unique(lp))
    if (length(support) == 1L) return(list(value = abs(mean(y) - p[1]), warning = ""))
    df <- min(cfg$ici_df, length(support) - 1L)
    if (df != 2L && df != 1L) stop("Unexpected ICI spline degrees of freedom.")
    knot <- median(lp)
    basis <- if (df == 2L && knot %in% range(lp)) {
      splines::ns(lp, knots = median(support[-c(1L, length(support))]))
    } else splines::ns(lp, df = df)
    x <- cbind(1, basis)
    if (engine$has_separation(x, y)) stop("Separation in ICI calibration.")
    fit <- engine$capture_warnings(glm.fit(x, y, family = binomial(),
      control = glm.control(maxit = 100L), singular.ok = FALSE))
    f <- fit$value
    if (!isTRUE(f$converged) || any(!is.finite(f$coefficients)) ||
        any(!is.finite(f$fitted.values))) stop("ICI calibration failed.")
    list(value = mean(abs(f$fitted.values - p)), warning = paste(fit$warnings, collapse = " | "))
  }

  summarize <- function(root, core) {
    message("Reading ", root)
    cache <- file.path(root, "checkpoint")
    sig <- readRDS(file.path(cache, "signature.rds"))
    engine <- new.env()
    sys.source(core, envir = engine)
    engine$check_dependencies()
    if (!is.null(sig$RNG)) do.call(RNGkind, as.list(sig$RNG))
    d <- sig$development
    cfg <- sig$cfg
    y <- d[[cfg$outcome]]
    read_draw <- function(prefix, b, suffix = "") {
      readRDS(file.path(cache, sprintf("%s_%04d%s.rds", prefix, b, suffix)))
    }
    outer <- lapply(seq_len(1000L), function(b) read_draw("development", b))
    keep <- vapply(outer, function(z) identical(z$status, "ok") &&
                     length(z$model$selected_columns) > 0L, logical(1))
    if (!any(keep)) stop("No evaluable outer resamples.")
    ids <- which(keep)
    new_cache <- file.path(root, if (smoke) "inner_refit_smoke" else "inner_refit_evaluable_v1")
    dir.create(new_cache, showWarnings = FALSE)
    fingerprint <- c(unname(tools::md5sum(c(core, file.path(cache, "signature.rds")))),
                     R.version.string, as.character(packageVersion("glmnet")),
                     as.character(packageVersion("lpSolve")), as.character(packageVersion("pROC")))
    signature_path <- file.path(new_cache, "signature.rds")
    if (file.exists(signature_path)) {
      if (!identical(readRDS(signature_path), fingerprint)) stop("Inner cache signature mismatch: ", new_cache)
    } else saveRDS(fingerprint, signature_path)
    pending <- ids[!file.exists(file.path(new_cache, sprintf("nested_%04d_K100.rds", ids)))]
    if (smoke) pending <- intersect(head(ids, 2L), pending)
    if (!is.null(cluster) && length(pending)) {
      parallel::clusterCall(cluster, function(libs, core, rng) {
        .libPaths(libs)
        if (!is.null(rng)) do.call(RNGkind, as.list(rng))
        worker_engine <- new.env()
        sys.source(core, envir = worker_engine)
        assign("bootstrap_worker_engine", worker_engine, envir = .GlobalEnv)
        NULL
      }, .libPaths(), core, sig$RNG)
    }
    worker <- function(b, fit_one, development, cfg, seed, outer_cache, cache) {
      fit_one(b, development, cfg, seed, outer_cache, cache,
          get("bootstrap_worker_engine", envir = .GlobalEnv))
    }
    environment(worker) <- baseenv()
    for (start in seq_len(ceiling(length(pending) / 20L))) {
      batch <- pending[seq.int((start - 1L) * 20L + 1L, min(start * 20L, length(pending)))]
      if (is.null(cluster)) {
        lapply(batch, refit_inner, development = d, cfg = cfg, seed = sig$seed,
               outer_cache = cache, cache = new_cache, engine = engine)
      } else {
        parallel::parLapplyLB(cluster, batch, worker, fit_one = refit_inner,
                             development = d, cfg = cfg, seed = sig$seed,
                             outer_cache = cache, cache = new_cache)
      }
      message("Inner refit completed in this run: ", min(start * 20L, length(pending)),
              "/", length(pending), " outer samples")
    }
    if (smoke) {
      for (b in head(ids, 2L)) {
        n <- readRDS(file.path(new_cache, sprintf("nested_%04d_K100.rds", b)))
        stopifnot(nrow(n$audit) == 100L,
                  identical(n$audit$included, n$audit$status == "eligible"),
                  all(nzchar(n$audit$selected_columns[n$audit$included])),
                  all(is.finite(n$inner_delta[n$audit$included, , drop = FALSE])))
        print(table(n$audit$status))
      }
      return(invisible(NULL))
    }
    tab <- read.csv(file.path(root, "performance_with_95CI.csv"), check.names = FALSE)
    metrics <- tab$Metric
    identities <- c("Calibration_intercept", "Calibration_slope", "OE_ratio")
    cutoff <- read.csv(file.path(root, "original_model_audit.csv"))$cutoff[1L]
    p0 <- read.csv(file.path(root, "development_predictions.csv"))$pred_prob
    stopifnot(length(y) == length(p0))
    logit_spec <- function(y, p, cutoff) {
      tn <- sum(y == 0 & p < cutoff)
      fp <- sum(y == 0 & p >= cutoff)
      if (tn + fp == 0L) stop("Specificity undefined.")
      log((tn + 0.5) / (fp + 0.5))
    }
    warnings <- list()
    ici_value <- function(y, p, iteration, sample) {
      z <- tryCatch(ici(y, p, cfg, engine), error = function(e) {
        stop("ICI ", sample, " iteration ", iteration, ": ", conditionMessage(e))
      })
      if (nzchar(z$warning)) warnings[[length(warnings) + 1L]] <<-
        data.frame(Iteration = iteration, Sample = sample, Warning = z$warning)
      z$value
    }
    train <- test <- matrix(NA_real_, length(ids), length(metrics), dimnames = list(NULL, metrics))
    nested <- matrix(NA_real_, length(ids), length(identities), dimnames = list(NULL, identities))
    inner_count <- integer(length(ids))
    inner_audit <- vector("list", length(ids))
    transform <- function(values, y, p, c) {
      values["OE_ratio"] <- log(values["OE_ratio"])
      values["Specificity"] <- logit_spec(y, p, c)
      values
    }
    raw_train <- train
    for (j in seq_along(ids)) {
      b <- ids[j]
      z <- outer[[b]]
      ii <- z$index
      pt <- z$model$pred_training
      pv <- engine$predict_pipeline(z$model, d, cfg)
      a <- z$training[metrics]
      t <- z$testing[metrics]
      a["ICI"] <- ici_value(y[ii], pt, b, "bootstrap_training")
      t["ICI"] <- ici_value(y, pv, b, "original_development_test")
      raw_train[j, ] <- a
      train[j, ] <- transform(a, y[ii], pt, z$model$cutoff)
      test[j, ] <- transform(t, y, pv, z$model$cutoff)
      n <- readRDS(file.path(new_cache, sprintf("nested_%04d_K100.rds", b)))
      stopifnot(nrow(n$audit) == 100L, nrow(n$inner_delta) == 100L)
      valid <- n$audit$included
      dd <- n$inner_delta[valid, identities, drop = FALSE]
      if (!nrow(dd) || any(!is.finite(dd))) stop("Unresolved inner calibration at outer iteration ", b)
      inner_count[j] <- nrow(dd)
      nested[j, ] <- train[j, identities] - colMeans(dd)
      inner_audit[[j]] <- data.frame(Outer_iteration = b, Inner_iteration = n$audit$iteration,
        Included = valid, Status = n$audit$status, Selected = n$audit$selected,
        Selected_columns = n$audit$selected_columns, Message = n$audit$message)
    }
    stopifnot(all(is.finite(train)), all(is.finite(test)), all(is.finite(nested)))
    tab$Apparent[metrics == "ICI"] <- ici_value(y, p0, 0L, "original_development")
    app <- transform(setNames(tab$Apparent, metrics), y, p0, cutoff)
    delta <- train - test
    bias <- colMeans(delta)
    quant <- function(v) unname(quantile(v, c(.025, .975), type = 7))
    for (j in seq_along(metrics)) {
      m <- metrics[j]
      back <- switch(m, OE_ratio = exp, Specificity = plogis, identity)
      observed_ci <- if (m %in% identities) c(NA_real_, NA_real_) else quant(raw_train[, m])
      corrected_ci <- if (m %in% identities) quant(nested[, m]) else quant(train[, m]) - bias[m]
      tab$Apparent_refit_CI_lower[j] <- observed_ci[1]
      tab$Apparent_refit_CI_upper[j] <- observed_ci[2]
      tab$Optimism_corrected[j] <- back(app[m] - bias[m])
      tab$Corrected_CI_lower[j] <- back(corrected_ci[1])
      tab$Corrected_CI_upper[j] <- back(corrected_ci[2])
      tab$Mean_signed_bias[j] <- bias[m]
      tab$Bias_MCSE[j] <- sd(delta[, m]) / sqrt(length(ids))
    }
    tab$Correction_scale[metrics == "Specificity"] <- "logit_with_0.5_count_correction"
    tab$Valid_bias_replicates <- tab$Valid_corrected_CI_replicates <-
      tab$Valid_apparent_refit <- length(ids)
    tab$Run_label <- "CONDITIONAL_ON_EVALUABLE_MODEL"
    # Apply the revised ICI rule to fixed-model summaries using existing indices.
    ext <- read.csv(file.path(root, "external_predictions.csv"))
    fixed_ici <- vapply(seq_along(outer), function(b) {
      ii <- outer[[b]]$index
      ici_value(y[ii], p0[ii], b, "fixed_development")
    }, numeric(1))
    ext_ici <- vapply(seq_len(1000L), function(b) {
      ii <- read_draw("external", b)$index
      ici_value(ext$kp[ii], ext$pred_prob[ii], b, "fixed_external")
    }, numeric(1))
    k <- match("ICI", metrics)
    tab$External[k] <- ici_value(ext$kp, ext$pred_prob, 0L, "original_external")
    tab[k, c("Apparent_fixed_model_CI_lower", "Apparent_fixed_model_CI_upper")] <- as.list(quant(fixed_ici))
    tab[k, c("External_CI_lower", "External_CI_upper")] <- as.list(quant(ext_ici))
    tab$Valid_external[k] <- tab$Valid_apparent_fixed[k] <- 1000L
    out <- file.path(root, "evaluable_model_inner_refit")
    dir.create(out, showWarnings = FALSE)
    engine$revision_csv(tab, file.path(out, "performance_with_95CI.csv"))
    engine$revision_csv(data.frame(Iteration = seq_along(keep), Included = keep,
      Reason = vapply(outer, function(z) {
        if (!identical(z$status, "ok")) z$error
        else if (!length(z$model$selected_columns)) "No_predictors_selected" else ""
      }, character(1))), file.path(out, "outer_inclusion.csv"))
    engine$revision_csv(data.frame(Iteration = ids, Valid_inner = inner_count, nested),
                        file.path(out, "nested_log_scale_summary.csv"))
    engine$revision_csv(do.call(rbind, inner_audit), file.path(out, "inner_inclusion.csv"))
    engine$revision_csv(if (length(warnings)) do.call(rbind, warnings) else
      data.frame(Iteration = integer(), Sample = character(), Warning = character()),
      file.path(out, "ICI_warnings.csv"))
    message(length(ids), "/1000 outer. Inner eligible min/median/max: ",
            paste(c(min(inner_count), median(inner_count), max(inner_count)), collapse = "/"))
    print(tab[, c("Metric", "Optimism_corrected", "Corrected_CI_lower", "Corrected_CI_upper")],
          row.names = FALSE)
  }
  summarize(root, core)
}
