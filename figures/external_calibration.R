library(dplyr)
library(splines)
external_complete <- revision$ext
stopifnot(nrow(external_complete) == 202, sum(external_complete$kp) == 131)

brier_score <- with(
  external_complete,
  mean((kp - pred_prob)^2)
)

weak_calibration_model <- glm(
  kp ~ lp,
  data = external_complete,
  family = binomial()
)

weak_calibration_ci <- confint.default(
  weak_calibration_model
)

calibration_model_intercept <- unname(
  coef(weak_calibration_model)["(Intercept)"]
)

calibration_slope <- unname(
  coef(weak_calibration_model)["lp"]
)

citl_model <- glm(
  kp ~ 1,
  offset = lp,
  data = external_complete,
  family = binomial()
)

calibration_in_the_large <- unname(
  coef(citl_model)["(Intercept)"]
)

citl_ci <- confint.default(citl_model)[
  "(Intercept)", 
]

calibration_results <- data.frame(
  N = nrow(external_complete),
  
  Calibration_model_intercept =
    calibration_model_intercept,
  
  Calibration_slope =
    calibration_slope,
  
  Calibration_in_the_large =
    calibration_in_the_large,
  
  Brier_score =
    brier_score
)

print(round(calibration_results, 3))

flexible_calibration_model <- glm(
  kp ~ ns(lp, df = 2),
  data = external_complete,
  family = binomial(link = "logit")
)

prob_limits <- quantile(
  external_complete$pred_prob,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)

prob_grid <- seq(
  from = prob_limits[1],
  to = prob_limits[2],
  length.out = 300
)

lp_grid <- qlogis(prob_grid)

smooth_prediction <- predict(flexible_calibration_model,
  newdata = data.frame(lp = lp_grid), type = "link", se.fit = TRUE)
observed_smooth <- plogis(smooth_prediction$fit)
smooth_lower <- plogis(smooth_prediction$fit - qnorm(.975) * smooth_prediction$se.fit)
smooth_upper <- plogis(smooth_prediction$fit + qnorm(.975) * smooth_prediction$se.fit)

pdf(
  file = "External_validation_calibration_curve_revised.pdf",
  width = 6,
  height = 6,
  family = "sans"
)

par(
  mar = c(5, 5, 2, 2),
  mgp = c(2.8, 0.8, 0),
  las = 1,
  bty = "l"
)

plot(
  NA,
  xlim = c(0, 1),
  ylim = c(0, 1),
  xlab = "Predicted probability",
  ylab = "Observed probability",
  axes = FALSE,
  xaxs = "i",
  yaxs = "i",
  cex.lab = 1.1
)

axis(
  side = 1,
  at = seq(0, 1, by = 0.2),
  labels = sprintf("%.1f", seq(0, 1, by = 0.2)),
  lwd = 1,
  cex.axis = 1
)

axis(
  side = 2,
  at = seq(0, 1, by = 0.2),
  labels = sprintf("%.1f", seq(0, 1, by = 0.2)),
  lwd = 1,
  cex.axis = 1
)

box(
  bty = "l",
  lwd = 1
)

polygon(c(prob_grid, rev(prob_grid)), c(smooth_lower, rev(smooth_upper)),
        col = adjustcolor("grey55", alpha.f = .22), border = NA)
mtext("Shading: pointwise 95% CI", side = 3, cex = .7)

abline(
  a = 0,
  b = 1,
  col = "grey60",
  lty = 3,
  lwd = 1.5
)

lines(
  x = prob_grid,
  y = observed_smooth,
  col = "black",
  lty = 1,
  lwd = 2.2
)

rug(
  external_complete$pred_prob,
  side = 1,
  ticksize = 0.025,
  col = "grey55",
  lwd = 0.6
)

legend(
  "topleft",
  legend = c(
    "Ideal",
    "External validation"
  ),
  col = c(
    "grey60",
            "black"
  ),
  lty = c(3, 1),
  lwd = c(1.5, 2.2),
  bty = "n",
  cex = 0.95
)

dev.off()

cat(
  "校准曲线已保存至：",
  normalizePath(
    "External_validation_calibration_curve_revised.pdf"
  ),
  "\n"
)
