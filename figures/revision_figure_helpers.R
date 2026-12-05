# Shared additions to the ORIGINAL six figure scripts; no model refitting.
revision_context <- function(code_dir, results) {
  root <- normalizePath(results)
  list(root = root, code_dir = code_dir,
       dev = read.csv(file.path(root, "development_predictions.csv")),
       ext = read.csv(file.path(root, "external_predictions.csv")),
       perf = read.csv(file.path(root, "performance_with_95CI.csv")),
       cutoff = read.csv(file.path(root, "original_model_audit.csv"))$cutoff)
}

.revision_curve_cache <- new.env(parent = emptyenv())
revision_curve_ci <- function(cohort) {
  if (exists(cohort, envir = .revision_curve_cache, inherits = FALSE))
    return(get(cohort, envir = .revision_curve_cache))
  d <- if (cohort == "development") revision$dev else revision$ext
  prefix <- if (cohort == "development") "development" else "external"
  files <- list.files(file.path(revision$root, "checkpoint"),
                      pattern = paste0("^", prefix, "_[0-9]{4}\\.rds$"), full.names = TRUE)
  stopifnot(length(files) == 1000L)
  threshold <- sort(unique(c(seq(.01, .90, .01), revision$cutoff)))
  specificity <- seq(0, 1, .01)
  nb <- matrix(NA_real_, length(files), length(threshold))
  se <- matrix(NA_real_, length(files), length(specificity))
  for (b in seq_along(files)) {
    i <- readRDS(files[b])$index
    stopifnot(length(i) == nrow(d), all(i >= 1 & i <= nrow(d)))
    y <- d$kp[i]; p <- d$pred_prob[i]
    nb[b, ] <- vapply(threshold, function(t)
      mean((p >= t) * (y - (1-y) * t/(1-t))), numeric(1))
    if (length(unique(y)) == 2L) {
      r <- pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
      se[b, ] <- pROC::coords(r, x = specificity, input = "specificity",
                              ret = "sensitivity", transpose = FALSE)$sensitivity
    }
  }
  ci <- function(m) t(apply(m, 2, quantile, probs = c(.025, .975), na.rm = TRUE))
  nbc <- ci(nb); sec <- ci(se)
  ans <- list(dca = data.frame(Threshold = threshold, lower = nbc[,1], upper = nbc[,2]),
              roc = data.frame(specificity = specificity, lower = sec[,1], upper = sec[,2]))
  assign(cohort, ans, envir = .revision_curve_cache)
  ans
}

revision_roc_band <- function(r, ci, colour) {
  polygon(c(ci$specificity, rev(ci$specificity)), c(ci$lower, rev(ci$upper)),
          col = adjustcolor(colour, alpha.f = .16), border = NA)
  lines(r$specificities, r$sensitivities, col = colour, lwd = 2)
  # pROC clips its plotting region to [0,1]; release it for the original legend.
  par(xpd = NA)
}

revision_calibration <- function() {
  # Same lowess smoother as rms::calibrate.default. Reuse the saved full-pipeline
  # bootstrap models, so variable selection is included; never fit them again.
  engine <- new.env(parent = globalenv())
  sys.source(file.path(revision$code_dir, "..", "model", "revision_bootstrap_core.R"), engine)
  sig <- readRDS(file.path(revision$root, "checkpoint", "signature.rds"))
  d <- revision$dev
  p <- sort(d$pred_prob)
  grid <- seq(p[5L], p[length(p)-4L], length.out = 50L)
  smooth_at <- function(y, p) {
    # A constant-risk model has calibration information only at that one risk;
    # extending its observed mean across 0--1 would invent unsupported curves.
    if (length(unique(p)) < 2L) {
      out <- rep(NA_real_, length(grid))
      out[abs(grid - p[1L]) < 1e-12] <- mean(y)
      return(out)
    }
    z <- lowess(p, y, iter = 0)
    approx(z$x, z$y, xout = grid, ties = mean)$y
  }
  apparent <- smooth_at(d$kp, d$pred_prob)
  files <- list.files(file.path(revision$root, "checkpoint"),
                      pattern = "^development_[0-9]{4}\\.rds$", full.names = TRUE)
  bias <- matrix(NA_real_, length(files), length(grid))
  training_curves <- bias
  for (b in seq_along(files)) {
    z <- readRDS(files[b])
    if (!identical(z$status, "ok")) next
    ptest <- engine$predict_pipeline(z$model, sig$development, sig$cfg)
    training_curves[b, ] <- smooth_at(d$kp[z$index], z$model$pred_training)
    bias[b, ] <- training_curves[b, ] - smooth_at(d$kp, ptest)
  }
  ans <- cbind(predy = grid, calibrated.orig = apparent,
               calibrated.corrected = apparent - colMeans(bias, na.rm = TRUE))
  bounds <- t(apply(training_curves, 2, quantile, probs = c(.025, .975), na.rm = TRUE))
  mean_bias <- colMeans(bias, na.rm = TRUE)
  # Location-shift approximation: treats the estimated mean optimism as fixed.
  # Does not estimate uncertainty in that mean; NOT a nested-bootstrap CI.
  intervals <- data.frame(predicted = grid, apparent = apparent,
    apparent_lower = bounds[, 1], apparent_upper = bounds[, 2],
    corrected = ans[, "calibrated.corrected"],
    corrected_lower = bounds[, 1] - mean_bias,
    corrected_upper = bounds[, 2] - mean_bias,
    mean_optimism = mean_bias,
    valid_apparent = colSums(is.finite(training_curves)),
    valid_optimism = colSums(is.finite(bias)))
  stopifnot(all(is.finite(as.matrix(intervals))),
            all(intervals$apparent_lower <= intervals$apparent_upper),
            all(intervals$corrected_lower <= intervals$corrected_upper))
  attr(ans, "intervals") <- intervals
  ans
}

revision_plot_calibration_separate <- function(cal_boot) {
  ci <- attr(cal_boot, "intervals")
  for (kind in c("apparent", "corrected")) {
    label <- if (kind == "apparent") "Apparent" else "Optimism-corrected"
    stem <- if (kind == "apparent") "Development_apparent_calibration_95CI" else
      "Development_optimism_corrected_calibration_95CI"
    draw <- function() {
      par(mar = c(5, 5, 2, 2), mgp = c(2.8, .8, 0), las = 1, bty = "l")
      plot(NA, xlim = c(0, 1), ylim = c(0, 1),
           xlab = "Predicted probability", ylab = "Observed probability",
           axes = FALSE, xaxs = "i", yaxs = "i", cex.lab = 1.1)
      for (side in 1:2) axis(side, at = seq(0, 1, .2),
        labels = sprintf("%.1f", seq(0, 1, .2)), lwd = 1, cex.axis = 1)
      box(bty = "l", lwd = 1)
      # The raw intervals are retained in CSV; clip only the displayed probability range.
      lo <- pmax(0, pmin(1, ci[[paste0(kind, "_lower")]]))
      hi <- pmax(0, pmin(1, ci[[paste0(kind, "_upper")]]))
      polygon(c(ci$predicted, rev(ci$predicted)), c(lo, rev(hi)),
              col = adjustcolor("grey55", alpha.f = .22), border = NA)
      mtext(if (kind == "apparent") "Shading: pointwise 95% bootstrap CI" else
        "Shading: approximate pointwise 95% CI", side = 3, cex = .7)
      abline(0, 1, col = "grey60", lty = 3, lwd = 1.5)
      lines(ci$predicted, ci[[kind]], col = "black", lty = 1, lwd = 2.2)
      rug(revision$dev$pred_prob, side = 1, ticksize = .025, col = "grey55", lwd = .6)
      legend("topleft", legend = c("Ideal", label), col = c("grey60", "black"),
             lty = c(3, 1), lwd = c(1.5, 2.2), bty = "n", cex = .95)
    }
    pdf(paste0(stem, ".pdf"), width = 6, height = 6, family = "sans")
    tryCatch(draw(), finally = dev.off())
    png(paste0(stem, ".png"), width = 6, height = 6, units = "in", res = 600,
        type = "cairo", bg = "white")
    tryCatch(draw(), finally = dev.off())
  }
}

revision_calibration_bars <- function(d) {
  # Ten equal-frequency groups, Wilson 95% binomial intervals for observed risk.
  # These are NOT confidence intervals for either smooth calibration curve.
  g <- pmin(10L, ceiling(rank(d$pred_prob, ties.method = "first") / nrow(d) * 10L))
  ans <- do.call(rbind, lapply(split(d, g), function(z) {
    n <- nrow(z); p <- mean(z$kp); a <- qnorm(.975)^2
    centre <- (p + a/(2*n))/(1+a/n)
    half <- qnorm(.975)*sqrt(p*(1-p)/n+a/(4*n*n))/(1+a/n)
    data.frame(predicted = mean(z$pred_prob), observed = p, n = n,
               lower = centre-half, upper = centre+half)
  }))
  arrows(ans$predicted, ans$lower, ans$predicted, ans$upper,
         angle = 90, code = 3, length = .035, col = "grey55", lwd = .8)
  points(ans$predicted, ans$observed, pch = 1, col = "grey45", cex = .65)
}
