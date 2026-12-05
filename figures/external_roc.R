library(pROC)

training_cutoff <- revision$cutoff
external_data <- revision$ext

roc_external <- roc(
  response = external_data$kp,
  predictor = external_data$pred_prob,
  levels = c(0, 1),
  direction = "<",
  ci = TRUE,
  ci.method = "delong",
  quiet = TRUE
)

auc_external <- as.numeric(auc(roc_external))
auc_row <- revision$perf[revision$perf$Metric == "AUC", ]
auc_ci_external <- c(auc_row$External_CI_lower, auc_row$External, auc_row$External_CI_upper)
roc_band <- revision_curve_ci("external")$roc

cat(
  sprintf(
    "External validation AUC = %.3f (95%% CI: %.3f–%.3f)\n",
    auc_external,
    auc_ci_external[1],
    auc_ci_external[3]
  )
)

curve_blue <- "#2C7FB8"
  
pdf(
  "ROC_external_validation.pdf",
  width = 6,
  height = 6
)

plot(
  roc_external,
  legacy.axes = TRUE,
  col = curve_blue,
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity"
)

revision_roc_band(roc_external, roc_band, curve_blue)
mtext("Shading: pointwise 95% CI (fixed model)", side = 3, cex = .7)

legend(
  "bottomright",
  legend = paste0(
    "AUC = ", sprintf("%.3f", auc_external),
    " (95% CI: ",
    sprintf("%.3f", auc_ci_external[1]), "-",
    sprintf("%.3f", auc_ci_external[3]), ")"
  ),
  bty = "n"
)

dev.off()

external_data$pred_class <- ifelse(
  external_data$pred_prob >= training_cutoff,
  1,
  0
)

confusion_matrix <- table(
  Actual = external_data$kp,
  Predicted = external_data$pred_class
)

print(confusion_matrix)

TN <- sum(
  external_data$kp == 0 &
    external_data$pred_class == 0
)

FP <- sum(
  external_data$kp == 0 &
    external_data$pred_class == 1
)

FN <- sum(
  external_data$kp == 1 &
    external_data$pred_class == 0
)

TP <- sum(
  external_data$kp == 1 &
    external_data$pred_class == 1
)

sensitivity_external <- TP / (TP + FN)

specificity_external <- TN / (TN + FP)

ppv_external <- TP / (TP + FP)

npv_external <- TN / (TN + FN)

accuracy_external <- (TP + TN) / (TP + TN + FP + FN)

external_roc_result <- data.frame(
  Dataset = "External validation cohort",
  N = nrow(external_data),
  Non_KP = sum(external_data$kp == 0),
  KP = sum(external_data$kp == 1),
  
  AUC = round(auc_external, 3),
  CI_lower = round(auc_ci_external[1], 3),
  CI_upper = round(auc_ci_external[3], 3),
  
  Fixed_cutoff = training_cutoff,
  
  TP = TP,
  FP = FP,
  TN = TN,
  FN = FN,
  
  Sensitivity = round(sensitivity_external, 3),
  Specificity = round(specificity_external, 3),
  PPV = round(ppv_external, 3),
  NPV = round(npv_external, 3),
  Accuracy = round(accuracy_external, 3)
)

print(external_roc_result)

cat(
  sprintf(
    paste0(
      "\nAt the prespecified training-set cutoff of %.3f:\n",
      "Sensitivity = %.3f\n",
      "Specificity = %.3f\n",
      "PPV = %.3f\n",
      "NPV = %.3f\n",
      "Accuracy = %.3f\n"
    ),
    training_cutoff,
    sensitivity_external,
    specificity_external,
    ppv_external,
    npv_external,
    accuracy_external
  )
)
