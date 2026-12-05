library(pROC)

data <- revision$dev

roc_obj <- roc(
  response = data$kp,
  predictor = data$pred_prob,
  levels = c(0, 1),      # 0 = 非KP，1 = KP
  direction = "<",
  ci = TRUE
)

auc_value <- auc(roc_obj)

auc_row <- revision$perf[revision$perf$Metric == "AUC", ]
auc_ci <- c(auc_row$Apparent_fixed_model_CI_lower, auc_row$Apparent,
            auc_row$Apparent_fixed_model_CI_upper)
roc_band <- revision_curve_ci("development")$roc

cat("AUC =", round(as.numeric(auc_value), 3), "\n")
cat(
  "95% CI =",
  round(as.numeric(auc_ci[1]), 3), "-",
  round(as.numeric(auc_ci[3]), 3), "\n"
)
curve_blue <- "#2C7FB8"
  
pdf("ROC_logistic_model.pdf", width = 6, height = 6)

plot(
  roc_obj,
  legacy.axes = TRUE,
  col = curve_blue,       # ROC曲线改为蓝色
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity"
)

revision_roc_band(roc_obj, roc_band, curve_blue)
mtext("Shading: pointwise 95% CI (fixed model)", side = 3, cex = .7)

legend(
  "bottomright",
  legend = paste0(
    "AUC = ", round(as.numeric(auc_value), 3),
    " (95% CI: ",
    round(as.numeric(auc_ci[1]), 3), "-",
    round(as.numeric(auc_ci[3]), 3), ")"
  ),
  bty = "n"
)

dev.off()
best_cutoff <- coords(
  roc_obj,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"),
  transpose = FALSE
)

best_cutoff <- round(best_cutoff, 3)
best_cutoff
roc_result <- data.frame(
  AUC = round(as.numeric(auc_value), 3),
  CI_lower = round(as.numeric(auc_ci[1]), 3),
  CI_upper = round(as.numeric(auc_ci[3]), 3),
  Best_cutoff = round(best_cutoff$threshold, 3),
  Sensitivity = round(best_cutoff$sensitivity, 3),
  Specificity = round(best_cutoff$specificity, 3)
)
